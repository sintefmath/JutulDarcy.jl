
struct CPRStorage{P, R, S, F, W, V, P_v, M}
    "pressure system"
    A_p::P
    "pressure residual"
    r_p::R
    "last pressure approximation"
    p::R
    "buffer of size equal to full system rhs"
    x_ps::S
    "buffer of size equal to full system rhs"
    r_ps::S
    "full system (operator)"
    A_ps::F
    "pressure weights"
    w_p::W
    "weight for right hand side"
    w_rhs::V
    np::Int
    block_size::Int
    number_of_components::Int
    "id for keeping track of usage, typically `objectid` of reservoir jacobian"
    id::UInt64
    "optional pressure-sized buffer"
    p_buffer::P_v
    "optional well+reservoir mappings for CPRW"
    well_reservoir_map::M
    float_type::DataType
end

function allocate_cpr_array(prototype, ::Type{T}, dimensions...) where T
    values = similar(prototype, T, dimensions...)
    fill!(values, zero(T))
    return values
end

function CPRStorage(p_prec, lin_op, full_jac, ncomp = missing;
        T = missing,
        p_buffer::Bool = true,
        well_reservoir_map = nothing,
        lsys = missing
    )
    T_b = eltype(full_jac)
    @assert T_b<:StaticMatrix
    if ismissing(T)
        T = eltype(T_b)
    end
    # TODO: Update the sizes here from well_map if it exists.
    @assert T<:Real
    ncell = size(full_jac, 1)
    if isnothing(well_reservoir_map)
        np = ncell
    else
        np = well_reservoir_map.np
    end
    bz = size(T_b, 1)
    if ismissing(ncomp)
        ncomp = bz
    end
    A_p, r_p, p = create_pressure_system(p_prec, full_jac, lsys, np, T, well_reservoir_map)
    prototype = nonzeros(full_jac)
    solution = allocate_cpr_array(prototype, T, ncell*bz)
    residual = allocate_cpr_array(prototype, T, ncell*bz)
    w_p = allocate_cpr_array(prototype, T, ncomp, np)
    w_rhs = zeros(T, ncomp)
    w_rhs[1] = one(T)
    w_rhs = SVector{ncomp, T}(w_rhs)
    if p_buffer
        p_buf = allocate_cpr_array(prototype, T, np)
    else
        p_buf = missing
    end
    return CPRStorage(A_p, r_p, p, solution, residual, lin_op, w_p, w_rhs, np, bz, ncomp, objectid(full_jac), p_buf, well_reservoir_map, T)
end

function CPRStorage(np::Int, bz::Int, lin_op, psys::Tuple, solution, residual, T = Float64, id = zero(UInt64); ncomp = bz)
    A_p, r_p, p = psys
    w_p = zeros(T, ncomp, np)
    w_rhs = zeros(T, ncomp)
    w_rhs[1] = one(T)
    w_rhs = SVector{ncomp, T}(w_rhs)
    return CPRStorage(A_p, r_p, p, solution, residual, lin_op, w_p, w_rhs, np, bz, ncomp, id, zeros(T, np), nothing, T)
end


mutable struct CPRAMGRebuildStorage{V, T}
    values::V
    squared_norm::T
end

"""
    CPRPreconditioner(p = reservoir_system_amg(), s = ILUZeroPreconditioner(); strategy = :quasi_impes, weight_scaling = :unit, update_frequency = 1, update_interval = :iteration, partial_update = true)

Construct a constrained pressure residual (CPR) preconditioner.

By default, this is a AMG-BILU(0) version (algebraic multigrid for pressure,
block-ILU(0) for the global system).

The default `amg_rebuild_tolerance = 0.05` gates scheduled full updates using
`norm(nonzeros(A_p) - previous_full_values)/norm(previous_full_values)`.
Changes at or below the tolerance take the partial-update path instead,
regardless of the partial-update interval. The reference is saved after each
successful full update; initialization and storage replacement always require
a full update. Set the tolerance to `0.0` to always perform scheduled full
updates without checking matrix changes. This assumes the pressure matrix's
sparsity pattern is fixed.
"""
mutable struct CPRPreconditioner{P, S} <: JutulPreconditioner
    storage::Union{CPRStorage, Nothing}
    pressure_precond::P
    system_precond::S
    strategy::Symbol
    variant::Symbol
    weight_scaling::Symbol
    update_frequency::Int             # Frequency for full pressure-preconditioner updates
    update_interval::Symbol           # iteration, ministep, step, ...
    update_frequency_partial::Int     # Frequency for partial pressure-preconditioner updates
    update_interval_partial::Symbol   # iteration, ministep, step, ...
    partial_update::Bool              # Enable partial pressure-preconditioner updates
    amg_rebuild_tolerance::Float64
    amg_rebuild_storage::Union{Nothing, CPRAMGRebuildStorage}
    full_system_correction::Bool
    p_rtol::Union{Float64, Nothing}
    npre::Int
    npost::Int
    mode::Symbol
    psolver
end

function CPRPreconditioner(p = reservoir_system_amg(), s = ILUZeroPreconditioner();
        strategy = :true_impes,
        variant = :cpr,
        weight_scaling = :unit,
        npre = 1,
        npost = 0,
        update_frequency = 1,
        update_interval = :iteration,
        update_frequency_partial = 1,
        update_interval_partial = :iteration,
        p_rtol = nothing,
        full_system_correction = true,
        partial_update = update_interval == :once,
        amg_rebuild_tolerance = 0.05,
        mode = :forward
    )
    if !(amg_rebuild_tolerance >= 0)
        throw(ArgumentError("amg_rebuild_tolerance must be nonnegative"))
    end
    return CPRPreconditioner(
        nothing,
        p,
        s,
        strategy,
        variant,
        weight_scaling,
        update_frequency,
        update_interval,
        update_frequency_partial,
        update_interval_partial,
        partial_update,
        amg_rebuild_tolerance,
        nothing,
        full_system_correction,
        p_rtol,
        npre,
        npost,
        mode,
        nothing
    )
end

function update_preconditioner!(cpr::CPRPreconditioner, lsys::Jutul.JutulLinearSystem, ctx_outer, model, storage, recorder, executor; update_system_precond = true, T = eltype(Jutul.vector_residual(lsys)))
    rmodel = reservoir_model(model)
    ctx = rmodel.context
    update_p, update_p_partial = update_cpr_internals!(
        cpr, lsys, model, storage, recorder, executor, T)
    # The full-system smoother follows the current Jacobian on every call,
    # independently of how much of the pressure AMG hierarchy is reused.
    if update_system_precond
        @tic "s-precond" update_preconditioner!(cpr.system_precond, lsys, ctx, model, storage, recorder, executor)
    end
    if update_p
        @tic "p-precond" update_preconditioner!(cpr.pressure_precond, cpr.storage.A_p, cpr.storage.r_p, ctx, executor)
        update_cpr_amg_rebuild_reference!(cpr)
    elseif update_p_partial
        @tic "p-precond (partial)" partial_update_preconditioner!(cpr.pressure_precond, cpr.storage.A_p, cpr.storage.r_p, ctx, executor)
    end
end

function initialize_cpr_storage!(cpr, model, lsys, bz, T)
    J = reservoir_jacobian(lsys)
    do_setup = isnothing(cpr.storage) || cpr.storage.id != objectid(J)
    if do_setup
        if cpr.variant == :cprw
            well_reservoir_map = cpr_construct_well_reservoir_map(model, lsys, bz)
        else
            well_reservoir_map = nothing
        end
        if cpr.full_system_correction
            op = linear_operator(lsys)
        else
            op = linear_operator(lsys[1,1])
        end
        cpr.storage = CPRStorage(cpr.pressure_precond, op, J, bz,
            well_reservoir_map = well_reservoir_map,
            lsys = lsys,
            T = T
        )
        cpr.amg_rebuild_storage = nothing
    end
    return do_setup
end

# GPUArrays fuses multi-array mapreduce into its existing reduction kernels.
function cpr_amg_rebuild_difference(values, reference)
    squared_difference(a, b) = abs2(a - b)
    initial_sum = zero(eltype(values))
    difference_squared = mapreduce(squared_difference, +, values, reference; init = initial_sum)
    return difference_squared
end

# Base's multi-array mapreduce materializes map(f, a, b), so sum over indices
# for ordinary CPU vectors instead.
function cpr_amg_rebuild_difference(values::Vector, reference::Vector)
    indices = eachindex(values, reference)
    initial_sum = zero(eltype(values))
    difference_squared = sum(indices; init = initial_sum) do i
        @inbounds difference = values[i] - reference[i]
        return abs2(difference)
    end
    return difference_squared
end

function cpr_amg_rebuild_change(values, reference::CPRAMGRebuildStorage)
    reference_values = reference.values
    difference_squared = cpr_amg_rebuild_difference(values, reference_values)
    reference_squared = reference.squared_norm
    finite_norms = isfinite(difference_squared) && isfinite(reference_squared)
    if !finite_norms
        return Inf
    elseif iszero(reference_squared)
        return iszero(difference_squared) ? 0.0 : Inf
    else
        relative_change_squared = difference_squared/reference_squared
        return sqrt(relative_change_squared)
    end
end

function cpr_amg_rebuild_compatible(values, reference::CPRAMGRebuildStorage)
    reference_values = reference.values
    same_type = typeof(values) === typeof(reference_values)
    same_axes = axes(values) == axes(reference_values)
    return same_type && same_axes
end

function cpr_amg_rebuild_supported(cpr)
    is_csr = cpr.storage.A_p isa Jutul.StaticSparsityMatrixCSR
    is_hypre = cpr.pressure_precond isa BoomerAMGPreconditioner
    return is_csr && !is_hypre
end

function cpr_amg_update_decision(cpr, full, partial, recorder = nothing)
    should_update_cpr(cpr, recorder, :startup) && return (true, false)
    tolerance = cpr.amg_rebuild_tolerance
    check_change = full && tolerance > 0 && cpr_amg_rebuild_supported(cpr)
    if check_change
        reference = cpr.amg_rebuild_storage
        pressure_matrix = cpr.storage.A_p
        values = nonzeros(pressure_matrix)
        compatible_reference = !isnothing(reference) && cpr_amg_rebuild_compatible(values, reference)
        if compatible_reference
            change = cpr_amg_rebuild_change(values, reference)
            within_tolerance = isfinite(change) && change <= tolerance
            if within_tolerance
                full = false
                partial = true
            end
        end
    end
    return full, partial
end

function update_cpr_amg_rebuild_reference!(cpr)
    tolerance = cpr.amg_rebuild_tolerance
    if iszero(tolerance) || !cpr_amg_rebuild_supported(cpr)
        cpr.amg_rebuild_storage = nothing
        return nothing
    end
    pressure_matrix = cpr.storage.A_p
    values = nonzeros(pressure_matrix)
    reference = cpr.amg_rebuild_storage
    needs_new_reference = isnothing(reference) || !cpr_amg_rebuild_compatible(values, reference)
    if needs_new_reference
        reference_values = copy(values)
        reference_squared = sum(abs2, values)
        cpr.amg_rebuild_storage = CPRAMGRebuildStorage(reference_values, reference_squared)
    else
        reference_values = reference.values
        copyto!(reference_values, values)
        reference_squared = sum(abs2, values)
        reference.squared_norm = reference_squared
    end
    return nothing
end

function pressure_matrix_from_global_jacobian(J::SparseMatrixCSC, T, lsys, well_reservoir_map::Nothing)
    nzval = zeros(T, nnz(J))
    n = size(J, 2)
    return SparseMatrixCSC(n, n, J.colptr, J.rowval, nzval)
end

function pressure_matrix_from_global_jacobian(J::Jutul.StaticSparsityMatrixCSR, T, lsys, well_reservoir_map::Nothing)
    nzval = allocate_cpr_array(nonzeros(J), T, nnz(J))
    n = size(J, 2)
    # Assume symmetry in sparse pattern, but not values.
    return Jutul.StaticSparsityMatrixCSR(
        nzval, Jutul.colvals(J), J.rowptr, n, n, J.backend;
        nthreads = J.nthreads, minbatch = J.minbatch,
        thread_type = J.thread_type
    )
end

function pressure_matrix_from_global_jacobian(sys_jac::Jutul.StaticSparsityMatrixCSR, T, lsys, well_reservoir_map)
    n = well_reservoir_map.np
    I = well_reservoir_map.I
    J = well_reservoir_map.J
    @assert length(I) == length(J)
    V = zeros(T, length(I))
    A = sparse(J, I, V, n, n)
    A_p_host = Jutul.StaticSparsityMatrixCSR(A;
        nthreads = sys_jac.nthreads,
        minbatch = sys_jac.minbatch
    )
    # Align reservoir variables
    nzmap_reservoir = well_reservoir_map.nzmap_11
    resize!(nzmap_reservoir, nnz(sys_jac))
    ncell = size(sys_jac, 1)
    nwell = size(A_p_host, 1) - ncell
    system_rowptr = Array(sys_jac.rowptr)
    system_colval = Array(Jutul.colvals(sys_jac))
    for row in 1:ncell
        for j in system_rowptr[row]:(system_rowptr[row + 1] - 1)
            col = system_colval[j]
            nzmap_reservoir[j] = find_sparse_position(A_p_host, row, col)
        end
    end
    # Well to well
    nzmap_well = well_reservoir_map.nzmap_22
    for w in 1:nwell
        ix = find_sparse_position(A_p_host, ncell + w, ncell + w)
        push!(nzmap_well, ix)
    end

    # Align well to reservoir variables
    nzmap_12 = well_reservoir_map.nzmap_12
    nzmap_21 = well_reservoir_map.nzmap_21
    for w in 1:nwell
        for cell in well_reservoir_map.well_cells[w]
            ix_12 = find_sparse_position(A_p_host, cell, ncell + w)
            push!(nzmap_12, ix_12)
            ix_21 = find_sparse_position(A_p_host, ncell + w, cell)
            push!(nzmap_21, ix_21)
        end
    end
    A_p = Jutul.transfer_csr_to_backend(sys_jac, A_p_host)
    is_adjoint = Jutul.represented_as_adjoint(lsys.matrix_layout)
    prepare_cprw_backend_maps!(well_reservoir_map, sys_jac, is_adjoint)
    return A_p
end

function cpr_backend_copy(prototype, source::AbstractVector{T}) where T
    if prototype isa Vector
        return source
    end
    destination = similar(prototype, T, length(source))
    copyto!(destination, source)
    return destination
end

function prepare_cprw_backend_maps!(map, system_matrix, is_adjoint)
    flatten(groups) = reduce(vcat, groups; init = eltype(groups)())
    map_12 = flatten(map.map_12)
    map_21 = flatten(map.map_21)
    map_22 = flatten(map.map_22)
    cells = flatten(map.well_cells)
    reservoir_cells = size(system_matrix, 1)
    wells = reduce(vcat,
        (fill(index + reservoir_cells, length(cells_at_well))
            for (index, cells_at_well) in enumerate(map.well_cells)); init = Int[])
    if is_adjoint
        entities_12 = wells
        entities_21 = cells
    else
        entities_12 = cells
        entities_21 = wells
    end
    wells_22 = collect((reservoir_cells + index
        for index in eachindex(map.map_22)))
    prototype = system_matrix.rowptr
    map.backend_data[] = (
        map_12 = cpr_backend_copy(prototype, map_12),
        map_21 = cpr_backend_copy(prototype, map_21),
        map_22 = cpr_backend_copy(prototype, map_22),
        entities_12 = cpr_backend_copy(prototype, entities_12),
        entities_21 = cpr_backend_copy(prototype, entities_21),
        wells_22 = cpr_backend_copy(prototype, wells_22),
        nzmap_11 = cpr_backend_copy(prototype, map.nzmap_11),
        nzmap_12 = cpr_backend_copy(prototype, map.nzmap_12),
        nzmap_21 = cpr_backend_copy(prototype, map.nzmap_21),
        nzmap_22 = cpr_backend_copy(prototype, map.nzmap_22)
    )
    return map
end

function create_pressure_system(p_prec, J, lsys, n, T, well_reservoir_map)
    J_p = pressure_matrix_from_global_jacobian(J, T, lsys, well_reservoir_map)
    prototype = nonzeros(J_p)
    return (
        J_p,
        allocate_cpr_array(prototype, T, n),
        allocate_cpr_array(prototype, T, n)
    )
end

function update_cpr_internals!(cpr::CPRPreconditioner, lsys, model, storage, recorder, executor, T)
    A = reservoir_jacobian(lsys)
    rmodel = reservoir_model(model)
    bz = number_of_components(rmodel.system)
    storage_changed = initialize_cpr_storage!(cpr, model, lsys, bz, T)
    do_p_update = storage_changed || should_update_cpr(cpr, recorder, :amg)
    do_p_update_partial = !do_p_update && should_update_cpr(cpr, recorder, :partial)
    ps = rmodel.primary_variables[:Pressure].scale
    # The pressure operator and weights always follow the current Jacobian.
    # The update intervals only select how its preconditioner is refreshed.
    rmodel = reservoir_model(model)
    ctx = rmodel.context
    @tic "weights" w_p = update_weights!(cpr, cpr.storage, model, storage, A, ps)
    cpr_s = cpr.storage
    A_p = cpr_s.A_p
    w_p = cpr_s.w_p
    rw_map = cpr_s.well_reservoir_map
    @tic "pressure system" update_pressure_system!(A_p, cpr.pressure_precond, A, w_p, ctx, executor, rw_map)
    if !isnothing(rw_map)
        cprw_fix_bhp_controlled_wells!(A_p, rw_map, model, storage,
            Jutul.represented_as_adjoint(matrix_layout(ctx)))
    end
    return cpr_amg_update_decision(cpr, do_p_update, do_p_update_partial, recorder)
end

# A BHP-controlled well's pressure is fixed by its control equation, which is not part of the
# CPRW pressure system. Its mass-balance row would make it a free, nearly volume-less node, so
# keep only the diagonal (the row's rhs is already zero): the pressure stage then keeps BHP fixed.
function cprw_fix_bhp_controlled_wells!(A_p::Jutul.StaticSparsityMatrixCSR, rw_map, model, storage,
        is_adjoint = false)
    model isa MultiModel || return A_p
    fkey = :Facility
    haskey(storage, fkey) || return A_p
    # A host-evaluated facility owns the current controls; its backend mirror
    # only receives numerical state updates.
    facility_storage, = Jutul.submodel_evaluation_pair(storage, model, fkey)
    cfg = facility_storage.state.WellGroupConfiguration
    offset = rw_map.np - sum(length, rw_map.well_ranges; init = 0)  # wells come last
    for (key, range) in zip(rw_map.wells, rw_map.well_ranges)
        well = physical_representation(model.models[key].domain)
        first_row = offset + first(range)
        info = well.multiwell
        if isnothing(info)
            cprw_fix_bhp_controlled_well!(A_p, cfg, key, first_row, length(range), is_adjoint)
        else
            # Merged wells retain their original control names and node ranges.
            for (index, name) in enumerate(info.names)
                start = info.nodes.pos[index]
                count = info.nodes.pos[index + 1] - start
                cprw_fix_bhp_controlled_well!(A_p, cfg, name, first_row + start - 1, count, is_adjoint)
            end
        end
    end
    return A_p
end

function cprw_fix_bhp_controlled_well!(A_p, cfg, name, first_row, count, is_adjoint)
    haskey(cfg.operating_controls, name) || return A_p
    if operating_control(cfg, name).target isa BottomHolePressureTarget
        cprw_zero_offdiagonals!(A_p, first_row, count, is_adjoint)
    end
    return A_p
end

function cprw_zero_offdiagonals!(A_p, first_row, count, is_adjoint = false)
    nz = nonzeros(A_p)
    cols = Jutul.colvals(A_p)
    for row in first_row:(first_row + count - 1)
        cprw_zero_offdiagonals_row!(nz, A_p.rowptr, cols, row, is_adjoint)
    end
    return A_p
end

@inline function cprw_zero_offdiagonals_row!(values, rowptr, columns, row, is_adjoint)
    @inbounds for position in rowptr[row]:(rowptr[row + 1] - 1)
        column = columns[position]
        column == row && continue
        if is_adjoint
            # A fixed-pressure row becomes a column. CPRW inserts both
            # directions of every well connection in the sparsity pattern.
            for opposite in rowptr[column]:(rowptr[column + 1] - 1)
                if columns[opposite] == row
                    values[opposite] = zero(eltype(values))
                    break
                end
            end
        else
            values[position] = zero(eltype(values))
        end
    end
    return nothing
end

cprw_fix_bhp_controlled_wells!(A_p, rw_map, model, storage, is_adjoint = false) = A_p

# CSC (default) version
function update_pressure_system!(A_p, p_prec, A, w_p, ctx, executor, ::Nothing)
    nz = nonzeros(A_p)
    nz_s = nonzeros(A)
    rows = rowvals(A_p)
    @assert size(nz) == size(nz_s)
    n = A.n
    # Update the pressure system with the same pattern in-place
    tb = minbatch(ctx, n)
    ncomp = size(w_p, 1)
    N = Val(ncomp)
    is_adjoint = Val(Jutul.represented_as_adjoint(matrix_layout(ctx)))
    Jutul.batch_for(1:n; minbatch = tb) do col
        update_row_csc!(nz, A_p, w_p, rows, nz_s, col, N, is_adjoint)
    end
end

function update_row_csc!(nz, A_p, w_p, rows, nz_s, col, ::Val{Ncomp}, ::Val{adjoint}) where {Ncomp, adjoint}
    @inbounds for j in nzrange(A_p, col)
        entity = ifelse(adjoint, col, rows[j])
        Ji = nz_s[j]
        nz[j] = reduce_to_pressure(Ji, w_p, entity, Ncomp, adjoint)
    end
end

# CSR version
function update_pressure_system!(A_p::Jutul.StaticSparsityMatrixCSR, p_prec, A::Jutul.StaticSparsityMatrixCSR, w_p, ctx, executor, ::Nothing)
    T_p = eltype(A_p)
    nz = nonzeros(A_p)
    nz_s = nonzeros(A)
    cols = Jutul.colvals(A)
    @assert size(nz) == size(nz_s)
    n = size(A_p, 1)
    # Update the pressure system with the same pattern in-place
    tb = minbatch(ctx, n)
    ncomp = size(w_p, 1)
    N = Val(ncomp)
    is_adjoint = Val(Jutul.represented_as_adjoint(matrix_layout(ctx)))
    update_rows_csr(nz, A_p, w_p, cols, nz_s, N, is_adjoint, n, tb)
end

function update_rows_csr(nz, A_p, w_p, cols, nz_s, N, is_adjoint, n, tb)
    Jutul.batch_for(1:n; minbatch = tb) do row
        update_row_csr!(nz, A_p, w_p, cols, nz_s, row, N, is_adjoint)
    end
end

function update_row_csr!(nz, A_p, w_p, cols, nz_s, row, ::Val{Ncomp}, ::Val{adjoint}) where {Ncomp, adjoint}
    @inbounds for j in nzrange(A_p, row)
        Ji = nz_s[j]
        # The weights belong to the forward equation row, which becomes the
        # column of the transposed block.
        entity = ifelse(adjoint, cols[j], row)
        nz[j] = reduce_to_pressure(Ji, w_p, entity, Ncomp, adjoint)
    end
end

function update_pressure_system!(A_p::Jutul.StaticSparsityMatrixCSR, p_prec, A_s::Jutul.StaticSparsityMatrixCSR, w_p, ctx, executor, well_reservoir_map)
    # CPRW has a different sparsity pattern than the reservoir matrix, so we
    # have to do some extra work to get everything in the right spots.
    T_p = eltype(A_p)
    nz_p = nonzeros(A_p)
    nz_s = nonzeros(A_s)
    cols = Jutul.colvals(A_s)
    np = size(A_p, 1)
    ncells = size(A_s, 1)
    @assert np == well_reservoir_map.np
    tb = minbatch(ctx, np)
    ncomp = size(w_p, 1)
    N = Val(ncomp)
    is_adjoint = Val(Jutul.represented_as_adjoint(matrix_layout(ctx)))
    cprw_update_pressure_system!(nz_p, nz_s, A_s, A_p, w_p, well_reservoir_map, tb, ncells, np, N, is_adjoint)
    return A_p
end

function cprw_update_pressure_system!(nz_p, nz_s, A_s, A_p, w_p, well_reservoir_map, tb, ncells, np,::Val{ncomp}, ::Val{is_adjoint}) where {ncomp, is_adjoint}
    (; map_12, map_21, map_22, nzmap_11, nzmap_12, nzmap_21, nzmap_22) = well_reservoir_map
    # Reservoir internal connections
    @assert length(nzmap_11) == length(nz_s)
    cols = Jutul.colvals(A_s)
    Jutul.batch_for(1:ncells; minbatch = tb) do cell
        @inbounds for pos_s in nzrange(A_s, cell)
            pos_p = nzmap_11[pos_s]
            Ji = nz_s[pos_s]
            entity = ifelse(is_adjoint, cols[pos_s], cell)
            nz_p[pos_p] = reduce_to_pressure(Ji, w_p, entity, ncomp, is_adjoint)
        end
    end
    # Reservoir differentiated wrt wells
    nz_12 = well_reservoir_map.nzval_12
    ix = 1
    @inbounds for i in eachindex(map_12)
        map_12_i = map_12[i]
        wc = well_reservoir_map.well_cells[i]
        # nzmap_12_i = nzmap_12[i]
        @inbounds for j in eachindex(map_12_i)
            cell = wc[j]
            Ji = nz_12[map_12_i[j]]
            entity = ifelse(is_adjoint, i + ncells, cell)
            nz_p[nzmap_12[ix]] = reduce_to_pressure(Ji, w_p, entity, ncomp, is_adjoint)
            ix += 1
        end
    end
    # Wells differentiated wrt reservoir
    nz_21 = well_reservoir_map.nzval_21
    ix = 1
    @inbounds for i in eachindex(map_21)
        map_21_i = map_21[i]
        @inbounds for j in eachindex(map_21_i)
            well = i + ncells
            Ji = nz_21[map_21_i[j]]
            entity = ifelse(is_adjoint, well_reservoir_map.well_cells[i][j], well)
            nz_p[nzmap_21[ix]] = reduce_to_pressure(Ji, w_p, entity, ncomp, is_adjoint)
            ix += 1
        end
    end
    # Wells differentiated wrt wells
    nz_22 = well_reservoir_map.nzval_22
    ix = 1
    @inbounds for i in eachindex(map_22, nzmap_22)
        map_22_i = map_22[i]
        @inbounds for j in eachindex(map_22_i)
            well = i + ncells
            Ji = nz_22[map_22_i[j]]
            nz_p[nzmap_22[ix]] = reduce_to_pressure(Ji, w_p, well, ncomp, is_adjoint)
            ix += 1
        end
    end
    return nz_p
end

function reduce_to_pressure(Ji, w_p, cell, Ncomp, adjoint)
    out = 0.0
    @inbounds for b = 1:Ncomp
        if adjoint
            out += Ji[1, b]*w_p[b, cell]
        else
            out += Ji[b, 1]*w_p[b, cell]
        end
    end
    return out
end

function operator_nrows(cpr::CPRPreconditioner)
    return size(cpr.storage.A_ps, 1)
end

using Krylov
function apply!(x, cpr::CPRPreconditioner, r0, arg...)
    cpr_s = cpr.storage
    # Get buffers and set working values
    r = cpr_s.r_ps
    @. r  = r0
    buf = cpr_s.x_ps
    A_ps = cpr_s.A_ps
    smoother = cpr.system_precond
    bz = cpr_s.block_size
    # Zero out buffer, just in case (assumed by some solvers)
    fill!(x, zero(eltype(x)))
    # presmooth
    if cpr.npre > 0
        @tic "cpr smoother" apply_cpr_smoother!(x, r, buf, smoother, A_ps, cpr.npre)
    end
    @tic "cpr pressure stage" apply_cpr_pressure_stage!(cpr, cpr_s, r, arg...)
    # postsmooth
    if cpr.npost > 0
        if cpr.mode == :adjoint
            fill!(buf, zero(eltype(buf)))
            @tic "p increment" increment_adjoint_pressure!(buf, cpr_s.p, bz, cpr_s.w_p, cpr_s.p_buffer)
            @. x += buf
            correct_residual!(r, A_ps, buf)
        else
            correct_residual_and_increment_pressure!(r, x, cpr_s.p, bz, buf, A_ps, cpr_s.p_buffer)
        end
        @tic "cpr smoother" apply_cpr_smoother!(x, r, buf, smoother, A_ps, cpr.npost, skip_last = true)
    elseif cpr.mode == :adjoint
        @tic "p increment" increment_adjoint_pressure!(x, cpr_s.p, bz, cpr_s.w_p, cpr_s.p_buffer)
    else
        @tic "p increment" increment_pressure!(x, cpr_s.p, bz, cpr_s.p_buffer)
    end
end

function apply_cpr_smoother!(x, r, buf, smoother, A_ps, n; skip_last = false)
    for i in 1:n
        apply!(buf, smoother, r)
        @. x += buf
        if i < n || !skip_last
            correct_residual!(r, A_ps, buf)
        end
    end
end

function correct_residual!(r, A, x)
    @tic "residual correction" mul!(r, A, x,
        -one(eltype(r)), one(eltype(r)))
end

function apply_cpr_pressure_stage!(cpr::CPRPreconditioner, cpr_s::CPRStorage, r, arg...)
    r_p, w_p, bz, Δp = cpr_s.r_p, cpr_s.w_p, cpr_s.block_size, cpr_s.p
    ncomp = cpr_s.number_of_components
    @tic "p rhs" update_p_rhs!(
        r_p, r, ncomp, bz, w_p, cpr_s.A_p, cpr.mode,
        cpr.pressure_precond)
    # Apply preconditioner to pressure part
    @tic "p apply" begin
        p_rtol = cpr.p_rtol
        p_precond = cpr.pressure_precond
        cpr_p_apply!(Δp, cpr, p_precond, r_p, p_rtol)
    end
end

function update_p_rhs!(r_p, y, ncomp, bz, w_p, pressure_matrix, mode,
        pressure_preconditioner)
    return update_p_rhs!(
        r_p, y, ncomp, bz, w_p, pressure_matrix, mode)
end

function cpr_p_apply!(Δp, cpr, p_precond, r_p, p_rtol)
    apply!(Δp, p_precond, r_p)
    if !isnothing(p_rtol)
        A_p = cpr.storage.A_p
        if isnothing(cpr.psolver)
            cpr.psolver = FgmresWorkspace(A_p, r_p)
        end
        psolve = cpr.psolver
        T = eltype(r_p)
        M = Jutul.PrecondWrapper(linear_operator(p_precond, T,
            nothing, nothing, nothing, nothing, nothing))
        fgmres!(psolve, A_p, r_p, Δp, M = M,
            rtol = convert(T, p_rtol), atol = convert(T, 1e-12),
            itmax = 20)
        @. Δp = psolve.x
    end
end

reservoir_residual(lsys) = lsys.r
reservoir_jacobian(lsys) = lsys.jac

function reservoir_residual(lsys::MultiLinearizedSystem)
    return lsys[1, 1].r
end

function reservoir_jacobian(lsys::MultiLinearizedSystem)
    return lsys[1, 1].jac
end

function update_weights!(cpr, cpr_storage::CPRStorage, model, storage, J, ps)
    np = cpr_storage.np
    w = cpr_storage.w_p
    rmodel = reservoir_model(model)
    rstorage = reservoir_storage(model, storage)
    nc = cpr_weights_for_reservoir!(rmodel, J, cpr, cpr_storage, rstorage, 0)
    if model isa MultiModel && haskey(model.models, :Fractures)
        fmodel = model.models[:Fractures]
        fstorage = storage[:Fractures]
        nf = cpr_weights_for_reservoir!(fmodel, J, cpr, cpr_storage, fstorage, nc)
    else
        nf = 0
    end
    last_porous_media_index = nf + nc
    if np > last_porous_media_index
        wr_map = cpr_storage.well_reservoir_map
        ncomp = size(w, 1)
        scaling = cpr.weight_scaling
        @assert !isnothing(wr_map)
        r = cpr_storage.w_rhs
        for (well, well_range) in zip(wr_map.wells, wr_map.well_ranges)
            first_column = last_porous_media_index + first(well_range)
            last_column = last_porous_media_index + last(well_range)
            w_i = view(w, :, first_column:last_column)
            nwell_cells = length(well_range)
            wstate = storage[well].state
            if cpr.strategy == :analytical
                update_analytical_cpr_weights!(
                    w_i, rmodel, wstate, nothing, nwell_cells, ncomp, scaling,
                    rmodel.context)
            else
                acc_i = wstate.TotalMasses
                update_true_impes_weights!(
                    w_i, acc_i, r, nwell_cells, ncomp, ps, scaling,
                    rmodel.context)
            end
        end
    end
    return w
end

function cpr_weights_for_reservoir!(model::SimulationModel, J, cpr, cpr_storage, storage, offset)
    np = cpr_storage.np
    nc = number_of_cells(model.domain)
    n = min(np, nc)
    r = cpr_storage.w_rhs
    w = view(cpr_storage.w_p, :, (offset+1):(offset+n))
    ncomp = size(w, 1)
    scaling = cpr.weight_scaling
    strategy = cpr.strategy
    if strategy == :true_impes
        eq_s = storage.equations[:mass_conservation]
        if eq_s isa ConservationLawTPFAStorage
            acc = eq_s.accumulation.entries
            ps = model.primary_variables[:Pressure].scale
        else
            acc = storage.state.TotalMasses
            # This term isn't scaled by dt, so use simple weights instead
            ps = 1.0
        end
        update_true_impes_weights!(
            w, acc, r, n, ncomp, ps, scaling, model.context)
    elseif strategy == :analytical
        rstate = storage.state
        update_analytical_cpr_weights!(
            w, model, rstate, r, n, ncomp, scaling, model.context)
    elseif strategy == :quasi_impes
        update_quasi_impes_weights!(
            w, J, r, n, ncomp, scaling, offset, model.context)
    elseif strategy == :none
        # Do nothing. Already set to one.
    else
        error("Unsupported strategy $(strategy)")
    end
    return n
end

function update_true_impes_weights!(
        w, acc, r, n, ncomp, pressure_scale, scaling, context)
    return true_impes!(w, acc, r, n, ncomp, pressure_scale, scaling)
end

function update_quasi_impes_weights!(
        w, J, r, n, ncomp, scaling, offset, context)
    is_adjoint = Jutul.represented_as_adjoint(matrix_layout(context))
    return quasi_impes!(w, J, r, n, ncomp, scaling, offset, is_adjoint)
end

function update_analytical_cpr_weights!(
        w, model, state, r, n, ncomp, scaling, context)
    return cpr_weights_no_partials!(w, model, state, r, n, ncomp, scaling)
end

function true_impes!(w, acc, r, n, bz, arg...)
    if bz == 2
        # Hard coded variants
        true_impes_2!(w, acc, r, n, bz, arg...)
    elseif bz == 3
        true_impes_3!(w, acc, r, n, bz, arg...)
    elseif bz == 4
        true_impes_4!(w, acc, r, n, bz, arg...)
    elseif bz == 5
        true_impes_5!(w, acc, r, n, bz, arg...)
    elseif bz == 8
        true_impes_8!(w, acc, r, n, bz, arg...)
    else
        true_impes_gen!(w, acc, r, n, Val(bz), arg...)
    end
end

function true_impes_2!(w, acc, r, n, bz, p_scale, scaling)
    r_p = SVector{2}(r)
    @inbounds for cell in 1:n
        W = acc[1, cell]
        O = acc[2, cell]

        ∂W∂p = W.partials[1]*p_scale
        ∂O∂p = O.partials[1]*p_scale

        ∂W∂s = W.partials[2]
        ∂O∂s = O.partials[2]

        A = @SMatrix [∂W∂p ∂O∂p; 
                      ∂W∂s ∂O∂s]
        invert_w!(w, A, r_p, cell, bz, scaling)
    end
end

function M_entry(acc, i, j, c)
    return @inbounds acc[j, c].partials[i]
end

# TODO: Turn these into @generated functions

function true_impes_3!(w, acc, r, n, bz, s, scaling)
    r_p = SVector{3}(r)
    f(i, j, c) = M_entry(acc, i, j, c)
    for c in 1:n
        A = @SMatrix    [s*f(1, 1, c) s*f(1, 2, c) s*f(1, 3, c);
                           f(2, 1, c) f(2, 2, c) f(2, 3, c);
                           f(3, 1, c) f(3, 2, c) f(3, 3, c)]
        invert_w!(w, A, r_p, c, bz, scaling)
    end
end

function true_impes_4!(w, acc, r, n, bz, s, scaling)
    r_p = SVector{4}(r)
    f(i, j, c) = M_entry(acc, i, j, c)
    for c in 1:n
        A = @SMatrix    [s*f(1, 1, c) s*f(1, 2, c) s*f(1, 3, c) s*f(1, 4, c);
                           f(2, 1, c) f(2, 2, c) f(2, 3, c) f(2, 4, c);
                           f(3, 1, c) f(3, 2, c) f(3, 3, c) f(3, 4, c);
                           f(4, 1, c) f(4, 2, c) f(4, 3, c) f(4, 4, c)]
        invert_w!(w, A, r_p, c, bz, scaling)
    end
end

function true_impes_5!(w, acc, r, n, bz, s, scaling)
    r_p = SVector{5}(r)
    f(i, j, c) = M_entry(acc, i, j, c)
    for c in 1:n
        A = @SMatrix    [s*f(1, 1, c) s*f(1, 2, c) s*f(1, 3, c) s*f(1, 4, c) s*f(1, 5, c);
                         f(2, 1, c) f(2, 2, c) f(2, 3, c) f(2, 4, c) f(2, 5, c);
                         f(3, 1, c) f(3, 2, c) f(3, 3, c) f(3, 4, c) f(3, 5, c);
                         f(4, 1, c) f(4, 2, c) f(4, 3, c) f(4, 4, c) f(4, 5, c);
                         f(5, 1, c) f(5, 2, c) f(5, 3, c) f(5, 4, c) f(5, 5, c)]
        invert_w!(w, A, r_p, c, bz, scaling)
    end
end

function true_impes_8!(w, acc, r, n, bz, s, scaling)
    r_p = SVector{8}(r)
    f(i, j, c) = M_entry(acc, i, j, c)
    for c in 1:n
        A = @SMatrix    [s*f(1, 1, c) s*f(1, 2, c) s*f(1, 3, c) s*f(1, 4, c) s*f(1, 5, c) s*f(1, 6, c) s*f(1, 7, c) s*f(1, 8, c);
                         f(2, 1, c) f(2, 2, c) f(2, 3, c) f(2, 4, c) f(2, 5, c) f(2, 6, c) f(2, 7, c) f(2, 8, c);
                         f(3, 1, c) f(3, 2, c) f(3, 3, c) f(3, 4, c) f(3, 5, c) f(3, 6, c) f(3, 7, c) f(3, 8, c);
                         f(4, 1, c) f(4, 2, c) f(4, 3, c) f(4, 4, c) f(4, 5, c) f(4, 6, c) f(4, 7, c) f(4, 8, c);
                         f(5, 1, c) f(5, 2, c) f(5, 3, c) f(5, 4, c) f(5, 5, c) f(5, 6, c) f(5, 7, c) f(5, 8, c);
                         f(6, 1, c) f(6, 2, c) f(6, 3, c) f(6, 4, c) f(6, 5, c) f(6, 6, c) f(6, 7, c) f(6, 8, c);
                         f(7, 1, c) f(7, 2, c) f(7, 3, c) f(7, 4, c) f(7, 5, c) f(7, 6, c) f(7, 7, c) f(7, 8, c);
                         f(8, 1, c) f(8, 2, c) f(8, 3, c) f(8, 4, c) f(8, 5, c) f(8, 6, c) f(8, 7, c) f(8, 8, c)]
        invert_w!(w, A, r_p, c, bz, scaling)
    end
end

function true_impes_gen!(w, acc, r, n, ::Val{bz}, p_scale, scaling) where bz
    r_p = SVector{bz}(r)
    r_T = eltype(r)
    A = MMatrix{bz, bz, r_T}(undef)
    for cell in 1:n
        @inbounds for i = 1:bz
            v = acc[i, cell]
            @inbounds A[1, i] = v.partials[1]*p_scale
            @inbounds for j = 2:bz
                A[j, i] = v.partials[j]
            end
        end
        invert_w!(w, SMatrix{bz, bz, r_T}(A), r_p, cell, bz, scaling)
    end
end

function quasi_impes!(w, J, r, n, bz, scaling, offset = 0, is_adjoint = false)
    r_p = SVector{bz}(r)
    Jutul.batch_for(1:n) do cell
        J_b = J[cell + offset, cell + offset]
        if !is_adjoint
            J_b = transpose(J_b)
        end
        invert_w!(w, J_b, r_p, cell, bz, scaling)
    end
end

@inline function invert_w!(w, J, r, cell, bz, scaling)
    tmp = J\r
    if scaling == :unit
        s = 1.0/norm(tmp)
    else
        s = 1.0
    end
    @inbounds for i = 1:bz
        w[i, cell] = tmp[i]*s
    end
end

function update_p_rhs!(r_p, y, ncomp, bz, w_p, p_prec, mode)
    n = length(y)÷bz
    if mode == :forward
        Jutul.batch_for(1:n; minbatch = 1000) do i
            v = 0.0
            @inbounds for b = 1:ncomp
                v += y[(i-1)*bz + b]*w_p[b, i]
            end
            @inbounds r_p[i] = v
        end
    else
        Jutul.batch_for(1:n; minbatch = 1000) do i
            @inbounds r_p[i] = y[(i-1)*bz + 1]
        end
    end
    for i in (n+1):length(r_p)
        r_p[i] = 0.0
    end
end

function correct_residual_and_increment_pressure!(r, x, Δp, bz, buf, A_ps, p_buf = missing)
    # x = x' + Δx
    # A (x' + Δx) = y
    # A x' = y'
    # y' = y - A*Δx
    # x = A \ y' + Δx
    fill!(buf, zero(eltype(buf)))
    n = min(length(r)÷bz, length(Δp))
    pressure_indices = 1:bz:(1 + (n - 1)*bz)
    pressure_increment = view(Δp, 1:n)
    buffer_pressure = view(buf, pressure_indices)
    solution_pressure = view(x, pressure_indices)
    @tic "p increment" begin
        buffer_pressure .= pressure_increment
        solution_pressure .+= pressure_increment
    end
    correct_residual!(r, A_ps, buf)
end

@inline function set_dp!(x, bz, Δp, i)
    @inbounds x[(i-1)*bz + 1] = Δp[i]
    @inbounds for j = 2:bz
        x[(i-1)*bz + j] = 0.0
    end
end

function increment_pressure!(x, Δp, bz, p_buf = missing)
    n = min(length(x)÷bz, length(Δp))
    pressure = view(x, 1:bz:(1 + (n - 1)*bz))
    pressure .+= view(Δp, 1:n)
    return x
end

function increment_adjoint_pressure!(x, Δp::AbstractVector, bz, weights, p_buf = missing)
    # The transpose of the forward weighted restriction lifts the pressure
    # correction into every mass-component equation.
    n = min(length(x) ÷ bz, length(Δp))
    components = size(weights, 1)
    blocks = reshape(x, bz, :)
    @views blocks[1:components, 1:n] .+= weights[:, 1:n] .* reshape(Δp[1:n], 1, n)
    return x
end


function should_update_pressure_subsystem(cpr, rec)
    interval = cpr.update_interval
    if isnothing(cpr.A_p)
        update = true
    elseif interval == :once
        update = false
    else
        it = Jutul.subiteration(rec)
        outer_step = Jutul.step(rec)
        ministep = Jutul.substep(rec)
        if interval == :iteration
            crit = true
            n = it
        elseif interval == :ministep
            n = ministep
            crit = it == 1
        elseif interval == :step
            n = outer_step
            crit = it == 1
        else
            error("Bad parameter update_frequency: $interval")
        end
        uf = cpr.update_frequency
        update = crit && (uf == 1 || (n % uf) == 1)
    end
    return update
end

function should_update_cpr(cpr, rec, type = :amg)
    if type == :startup
        # If we are at the first step and first substep, then we should do a
        # full refresh since we could have an AMG from a completely different
        # simulation.
        if cpr.mode != :forward
            return false
        end
        if isnothing(rec)
            return false
        end
        if Jutul.step(rec) != 1
            return false
        end
        if Jutul.substep(rec) != 1
            return false
        end
        return iszero(Jutul.subiteration(rec))
    elseif type == :partial
        if !cpr.partial_update
            return false
        end
        interval, update_frequency = cpr.update_interval_partial, cpr.update_frequency_partial
    else
        @assert type == :amg
        if should_update_cpr(cpr, rec, :startup)
            return true
        end
        interval, update_frequency = cpr.update_interval, cpr.update_frequency
    end
    if isnothing(cpr.storage)
        return true
    end
    if interval == :once
        return false
    end

    iteration = Jutul.subiteration(rec) + 1
    if interval == :iteration
        index = iteration
    elseif interval == :ministep
        if iteration != 1
            return false
        end
        index = Jutul.substep(rec)
    elseif interval == :step
        if iteration != 1
            return false
        end
        if Jutul.substep(rec) != 1
            return false
        end
        index = Jutul.step(rec)
    else
        error("Bad parameter update_frequency: $interval")
    end
    if update_frequency == 1
        return true
    end
    return index % update_frequency == 1
end

function cpr_construct_well_reservoir_map(model::SimulationModel, lsys, bz)
    return nothing
end

function cprw_pattern_indices(matrix)
    rows, columns, = findnz(matrix)
    return rows, columns
end

function cprw_pattern_indices(matrix::Jutul.StaticSparsityMatrixCSR)
    rowptr = Array(matrix.rowptr)
    colval = Array(Jutul.colvals(matrix))
    rows = Vector{eltype(colval)}(undef, length(colval))
    for row in axes(matrix, 1)
        for position in rowptr[row]:(rowptr[row + 1] - 1)
            rows[position] = row
        end
    end
    return rows, colval
end

function cpr_host_matrix(matrix::Jutul.StaticSparsityMatrixCSR)
    if matrix.rowptr isa Vector
        return matrix
    end
    return Jutul.StaticSparsityMatrixCSR(
        Array(nonzeros(matrix)), Array(Jutul.colvals(matrix)),
        Array(matrix.rowptr), size(matrix, 1), size(matrix, 2), nothing;
        nthreads = 1, minbatch = matrix.minbatch,
        thread_type = :serial)
end

cpr_host_matrix(matrix) = matrix

function cpr_construct_well_reservoir_map(model::MultiModel, lsys, bz)
    num_simple_wells = 0
    simple_well_keys = Symbol[]
    well_ranges = UnitRange{Int}[]
    for (k, m) in pairs(model.models)
        if k == :Reservoir
            continue
        end
        stop = true
        if model_or_domain_is_well(m)
            w = physical_representation(m.domain)
            if w isa SimpleWell
                n = number_of_cells(w)
                push!(well_ranges, (num_simple_wells + 1):(num_simple_wells + n))
                num_simple_wells += n
                push!(simple_well_keys, k)
                stop = false
            end
        end
        if stop
            break
        end
    end

    function weq_positions(J, cell_i, cell_j, row_index, column_index,
            ::Val{bz}) where bz
        out = @MMatrix zeros(Int64, bz, bz)
        for eq in 1:bz
            for der in 1:bz
                row = row_index(cell_i, eq)
                column = column_index(cell_j, der)
                position = find_sparse_position(J, row, column)
                @assert position > 0 "Missing CPRW Jacobian entry at ($row, $column)"
                out[eq, der] = position
            end
        end
        return SMatrix{bz, bz, Int64, bz*bz}(out)
    end

    function well_positions(wcells, wperf, lsys_block, row_index, column_index, bz)
        vbz = Val(bz)
        jacobian = cpr_host_matrix(lsys_block.jac)
        return map(i -> weq_positions(jacobian,
            wcells[i], wperf[i], row_index, column_index, vbz),
            eachindex(wcells))
    end


    # For each well find the list of cells and corresponding sparsity + indices
    # since these are not blocks.
    J_rr = lsys[1, 1].jac
    I, J = cprw_pattern_indices(J_rr)
    ncell = size(J_rr, 1)

    bz = bz + model_is_thermal(reservoir_model(model))
    reservoir_index(cell, component) = bz*(cell - 1) + component
    well_cells = Vector{Int64}[]
    map_T = Vector{Vector{SMatrix{bz, bz, Int64, bz*bz}}}
    map_12 = map_T()
    map_21 = map_T()
    map_22 = map_T()
    map_well = map_T()

    for (group, k) in enumerate(simple_well_keys)
        wmodel = model.models[k]
        w = physical_representation(wmodel.domain)
        nwell_cells = length(well_ranges[group])
        model_offset = bz*(first(well_ranges[group]) - 1)
        well_layout = matrix_layout(wmodel.context)
        well_index(cell, component) = model_offset +
            Jutul.alignment_linear_index(cell, component, nwell_cells, bz, well_layout)
        # This map is constructed once on the host. The completed index arrays
        # are moved to the execution backend by prepare_cprw_backend_maps!.
        perforations = w.perforations
        cells_by_node = [Int[] for _ in well_ranges[group]]
        for (node, cell) in zip(Array(perforations.self), Array(perforations.reservoir))
            push!(cells_by_node[node], cell)
        end
        for (local_node, i) in enumerate(well_ranges[group])
            wc = cells_by_node[local_node]
            push!(well_cells, wc)
            # Reservoir differentiated with respect to wells
            push!(map_12, well_positions(wc, fill(local_node, length(wc)),
                lsys[1, 2], reservoir_index, well_index, bz))
            # Wells differentiated with respect to reservoir
            push!(map_21, well_positions(fill(local_node, length(wc)), wc,
                lsys[2, 1], well_index, reservoir_index, bz))
            # Wells differentiated with respect to wells
            push!(map_22, well_positions([local_node], [local_node],
                lsys[2, 2], well_index, well_index, bz))
            # Extend sparsity to include well cells
            for c in wc
                push!(I, c)
                push!(J, i + ncell)

                push!(J, c)
                push!(I, i + ncell)
            end
            push!(I, i + ncell)
            push!(J, i + ncell)
        end
    end

    nzmap_reservoir = Int[]
    nzmap_12 = Int[]
    nzmap_21 = Int[]
    nzmap_well = Int[]

    well_reservoir_map = (
        wells = simple_well_keys,
        well_ranges = well_ranges,
        I = I,
        J = J,
        np = ncell + num_simple_wells,
        well_cells = well_cells,
        map_12 = map_12,
        map_21 = map_21,
        map_22 = map_22,
        nzmap_11 = nzmap_reservoir,
        nzmap_12 = nzmap_12,
        nzmap_21 = nzmap_21,
        nzmap_22 = nzmap_well,
        nzval_12 = nonzeros(lsys[1, 2].jac),
        nzval_21 = nonzeros(lsys[2, 1].jac),
        nzval_22 = nonzeros(lsys[2, 2].jac),
        backend_data = Ref{Any}(nothing)
    )
    return well_reservoir_map
end
