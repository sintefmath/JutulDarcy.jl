"""
    coarsen_reservoir_model(fine_model::MultiModel, partition; functions = Dict(), well_arg = Dict(), kwarg...)

Coarsens a fine reservoir model based on the provided partitioning scheme.

# Arguments
- `fine_model::MultiModel`: The fine-scale reservoir model to be coarsened.
- `partition`: The vector used to coarsen the model.
- `functions`: A dictionary of functions to be applied during the coarsening process. Defaults to an empty dictionary.
- `well_arg`: A dictionary of well arguments to be considered during coarsening. Defaults to an empty dictionary.
- `kwarg...`: Additional keyword arguments that are passed onto (`setup_reservoir_model`)[@ref].

# Returns
- A coarsened reservoir model.
"""
function coarsen_reservoir_model(fine_model::MultiModel, partition; functions = Dict(), well_arg = Dict(), kwarg...)
    reservoir = reservoir_domain(fine_model)
    creservoir = coarsen_reservoir(reservoir, partition, functions = functions)

    wells = get_model_wells(fine_model, data_domain = true)
    cwells = []
    for (k, well) in pairs(wells)
        if haskey(well_arg, k)
            wkw = well_arg[k]
        else
            wkw = NamedTuple()
        end
        push!(cwells, coarsen_well(well, creservoir, reservoir, partition; wkw...))
    end
    split_wells = !haskey(fine_model.models, :Facility)

    fine_reservoir_model = reservoir_model(fine_model)
    sys = fine_reservoir_model.system

    thermal = haskey(Jutul.get_primary_variables(fine_reservoir_model), :Temperature)

    coarse_model = setup_reservoir_model(creservoir, sys;
        wells = cwells,
        split_wells = split_wells,
        thermal = thermal,
        kwarg...
    )
    # Variables etc.
    ncoarse = maximum(partition)
    subcells = zeros(Int, ncoarse)
    for i in 1:ncoarse
        subcells[i] = findfirst(isequal(i), partition)
    end
    coarse_keys = keys(coarse_model.models)
    fine_keys = keys(fine_model.models)
    @assert sort([coarse_keys...]) == sort([fine_keys...]) "Coarse keys $coarse_keys does not match fine keys $fine_keys"
    for mkey in keys(coarse_model.models)
        cm = coarse_model.models[mkey]
        fm = fine_model.models[mkey]
        if mkey == :Reservoir
            fmap = FiniteVolumeGlobalMap(subcells, Int[])
            fmap::FiniteVolumeGlobalMap
        elseif mkey in keys(wells)
            # A bit hackish to get this working for wells
            nnode = length(unique(cm.domain.representation.perforations.self))
            fmap = FiniteVolumeGlobalMap(ones(Int, nnode), Int[])
        else
            fmap = TrivialGlobalMap()
        end
        for vartype in [:parameters, :primary, :secondary]
            vars = Jutul.get_variables_by_type(fm, vartype)
            cvars = Jutul.get_variables_by_type(cm, vartype)
            empty!(cvars)
            for (k, var) in pairs(vars)
                cvars[k] = Jutul.subvariable(var, fmap)
            end
        end
    end
    coarse_parameters = setup_parameters(coarse_model)
    return (coarse_model, coarse_parameters)
end

function coarsen_reservoir(D::DataDomain, partition;
        functions = Dict(),
        preserve_faults = true
    )
    if !haskey(functions, :permeability)
        functions[:permeability] = Jutul.CoarsenByHarmonicAverage()
    end
    if !haskey(functions, :porosity)
        functions[:porosity] = Jutul.CoarsenByVolumeAverage()
    end
    if !haskey(functions, :pore_volume)
        functions[:pore_volume] = Jutul.CoarsenBySum()
    end
    if haskey(D, :pore_volume_multiplier)
        functions[:pore_volume_multiplier] = Jutul.CoarsenByVolumeAverage()
    end
    if haskey(D, :min_coordinate)
        functions[:min_coordinate] = Jutul.CoarsenByMinimum()
    end
    if haskey(D, :max_coordinate)
        functions[:max_coordinate] = Jutul.CoarsenByMaximum()
    end
    D_c = Jutul.coarsen_data_domain(D, partition, functions = functions)
    # Fine-grid corners and half-face geometry do not describe the coarse mesh.
    delete!(D_c.data, :cpgrid_corners)
    delete!(D_c.data, :half_face_centroids)
    D_c[:ijk_permeability, NoEntity()] = false
    if preserve_faults
        G_c = physical_representation(D_c)
        fine_faults  = get_faults(D)
        for (name, fine_fault) in fine_faults
            coarse_fault = Int[]
            for f_c in 1:number_of_faces(G_c)
                fine_faces = G_c.coarse_faces_to_fine[f_c]
                if any(in(fine_fault), fine_faces)
                    push!(coarse_fault, f_c)
                end
            end
            unique!(coarse_fault)
            tag_fault!(G_c, coarse_fault, name)
        end
    end
    return D_c
end

function coarsen_well(wd::DataDomain, creservoir::DataDomain, reservoir::DataDomain, partition; kwarg...)
    well = physical_representation(wd)
    cells = unique(partition[well.perforations.reservoir])
    is_simple = well isa SimpleWell
    wcent = wd[:cell_centroids, Cells()]
    if size(wcent, 1) == 3
        d = wcent[3, 1]
    else
        d = missing
    end
    return setup_well(creservoir, cells;
        name = well.name,
        reference_depth = d,
        simple_well = is_simple,
        kwarg...
    )
end

struct CoarsenByPoreVolume <: Jutul.AbstractCoarseningFunction
    fine_pv::Vector{Float64}
end

function Jutul.inner_apply_coarsening_function(finevals, fine_indices, op::CoarsenByPoreVolume, coarse, fine, row, name, entity)
    subvols = op.fine_pv[fine_indices]
    return sum(finevals.*subvols)/sum(subvols)
end

"""
    coarsen_reservoir_state(coarse_model, fine_model, fine_state0; functions = Dict(), default = missing)

Coarsens the reservoir state from a fine model to a coarse model.

# Arguments
- `coarse_model`: The coarse model to which the state will be coarsened.
- `fine_model`: The fine model from which the state will be coarsened.
- `fine_state0`: The initial state of the fine model.
- `functions`: A dictionary of functions to apply during the coarsening process. Defaults to an empty dictionary.
- `default`: The default value to use if no function is provided for a specific operation. Defaults to `missing`.

# Returns
- The coarsened state of the reservoir.
"""
function coarsen_reservoir_state(coarse_model, fine_model, fine_state0; functions = Dict(), default = missing)
    coarse_state0 = Dict{Symbol, Any}()

    if haskey(fine_state0, :Reservoir)
        # We ignore the wells, better to re-initialize
        fine_state0 = fine_state0[:Reservoir]
    end
    coarse_rmodel = reservoir_model(coarse_model)
    fine_rmodel = reservoir_model(fine_model)

    coarse_reservoir = reservoir_domain(coarse_rmodel)
    fine_reservoir = reservoir_domain(fine_rmodel)

    if ismissing(default)
        pv = pore_volume(fine_reservoir)
        default = CoarsenByPoreVolume(pv)
    end
    cg = physical_representation(coarse_reservoir)
    coarse_to_cells = map(i -> findall(isequal(i), cg.partition), 1:maximum(cg.partition))
    ncoarse = number_of_cells(coarse_reservoir)
    for (k, v) in pairs(fine_state0)
        if associated_entity(fine_rmodel[k]) == Cells() && eltype(v)<:AbstractFloat
            if v isa AbstractVector
                coarseval = zeros(ncoarse)
            else
                coarseval = zeros(size(v, 1), ncoarse)
            end
            f = get(functions, k, default)
            coarse_state0[k] = Jutul.apply_coarsening_function!(coarseval, v, f, coarse_reservoir, fine_reservoir, k, Cells(), coarse_to_cells = coarse_to_cells)
        end
    end
    return setup_reservoir_state(coarse_model, coarse_state0)
end

function partition_reservoir(case::JutulCase, coarsedim, method = missing; kwarg...)
    return partition_reservoir(case.model, coarsedim, method; parameters = case.parameters, kwarg...)
end

"""
    partition_active_cells(N, nblocks, partitioner, groups, active; kwarg...)

Partition the graph of the connections `N` restricted to the cells where
`active` is true. Each inactive cell is put in the block of a neighbor (or
block 1 if it has no partitioned neighbor).
"""
function partition_active_cells(N, nblocks, partitioner, groups, active; kwarg...)
    nc = length(active)
    ia = findall(active)
    local_index = zeros(Int, nc)
    local_index[ia] = eachindex(ia)
    keep = [active[N[1, f]] && active[N[2, f]] for f in axes(N, 2)]
    groups_a = Vector{Vector{Int}}()
    for g in groups
        g_a = unique(local_index[filter(c -> active[c], g)])
        length(g_a) > 1 && push!(groups_a, g_a)
    end
    p_a = Jutul.partition_hypergraph(local_index[N[:, keep]], nblocks, partitioner;
        num_nodes = length(ia), groups = groups_a, kwarg...)
    p = zeros(Int, nc)
    p[ia] = p_a
    for f in axes(N, 2)
        l, r = N[1, f], N[2, f]
        if p[l] == 0 && p[r] > 0
            p[l] = p[r]
        elseif p[r] == 0 && p[l] > 0
            p[r] = p[l]
        end
    end
    p[p .== 0] .= 1
    return p
end

"""
    partition_reservoir(model::JutulModel, coarsedim::Union{Tuple, Int}, method = missing)

Partition the reservoir model into coarser grids.

# Arguments
- `model::JutulModel`: The reservoir model to be partitioned.
- `coarsedim::Union{Tuple, Int}`: The dimensions for the coarser grid. Can be a
  tuple specifying dimensions or an integer to specify the total number of
  desired coarse blocks.
- `method`: Optional. The method to use for partitioning. Defaults to `missing`.
- `partitioner_conn_type`: Optional. The type of connection to use for the
  partition. Can be :trans, :logtrans or :unit.
- `wells_in_single_block`: Optional. A boolean indicating whether wells should
  be contained within a single coarse block. Defaults to false.
- `compartments`: Optional. A vector specifying compartments for the cells.
  Cells in different compartments will not be grouped together during
  coarsening.
- `active_cells`: Optional. A boolean vector over the cells. Only the active
  cells are partitioned, and each inactive cell (e.g. a ghost cell of an MPI
  process) is put in the block of a neighbor.

The model can also be a submodel (e.g. the model of an MPI process), which is
partitioned in its own cell numbering.
- `kwarg...`: Additional keyword arguments that are passed onto the partitioner.

# Returns
- A partitioned version of the reservoir model.

"""
function partition_reservoir(model::JutulModel, coarsedim::Union{Tuple, Int}, method = missing;
        parameters = setup_parameters(model),
        wells_in_single_block = false,
        kwarg...
    )
    domain = reservoir_domain(model)
    if wells_in_single_block
        well_groups = partitioner_well_groups(model)
    else
        well_groups = missing
    end
    return partition_reservoir(domain, coarsedim, method;
        parameters = parameters,
        wells_in_single_block = wells_in_single_block,
        well_groups = well_groups,
        global_cells = reservoir_global_cells(model),
        kwarg...
    )
end

function partition_reservoir(domain::DataDomain, coarsedim::Union{Tuple, Int}, method = missing;
        parameters = missing,
        wells_in_single_block = false,
        preserve_faults = true,
        partitioner_conn_type = :trans,
        compartments = missing,
        well_groups = missing,
        global_cells = missing,
        active_cells = missing,
        kwarg...
    )
    mesh = reservoir_mesh(domain)

    if coarsedim isa Int
        method = :metis
        coarsedim > 0 || throw(ArgumentError("Number of blocks must be positive, was $coarsedim."))
    else
        length(coarsedim) == dim(mesh) || throw(ArgumentError("coarsedim argument must be tuple of equal length to dimension of grid (e.g. (5, 5, 5) for 3D)"))
        if ismissing(method)
            method = :centroids
        else
            method in (:ijk, :centroids) || throw(ArgumentError("When coarsedim is a tuple, method must be either :ijk or :centroids"))
        end
    end

    if method in (:ijk, :centroids)
        ismissing(active_cells) || throw(ArgumentError("active_cells is only supported for graph partitioners, not method = $method."))
        p = Jutul.cartesian_partition(domain, coarsedim, method)
    else
        if method == :metis
            partitioner = Jutul.MetisPartitioner()
        elseif method == :linear
            partitioner = Jutul.LinearPartitioner()
        elseif method == :kahypar
            partitioner = Jutul.KaHyParPartitioner()
        else
            partitioner = method
        end
        partitioner::Jutul.JutulPartitioner
        N, T, domain_well_groups = partitioner_input(domain, parameters,
            conn = partitioner_conn_type,
            preserve_faults = preserve_faults,
            global_cells = global_cells
        )
        if ismissing(well_groups)
            well_groups = domain_well_groups
        end
        if !ismissing(compartments)
            l = N[1, :]
            r = N[2, :]
            keep = compartments[l] .== compartments[r]
            N = N[:, keep]
        end
        if wells_in_single_block
            groups = well_groups
        else
            groups = Vector{Vector{Int}}()
        end
        if ismissing(active_cells)
            p = Jutul.partition_hypergraph(N, coarsedim, partitioner, groups = groups, kwarg...)
        else
            p = partition_active_cells(N, coarsedim, partitioner, groups, active_cells; kwarg...)
        end
        p = Int64.(p)
    end
    if ismissing(compartments)
        weights = ones(number_of_faces(mesh))
    else
        neigh = get_neighborship(mesh)
        l = neigh[1, :]
        r = neigh[2, :]
        keep = compartments[l] .== compartments[r]
        weights = Float64.(keep)
    end
    if preserve_faults
        faults = get_faults(mesh)
        for (name, fault) in faults
            for f in fault
                weights[f] = 0.0
            end
        end
    end
    p = Jutul.process_partition(mesh, p, weights = weights)
    if wells_in_single_block && !ismissing(well_groups)
        # Could have split up things that are actually connected by wells.
        for group in well_groups
            group_t = unique!(p[group])
            for i in 2:length(group_t)
                p[findall(isequal(group_t[i]), p)] .= group_t[1]
            end
        end
    end
    p = Jutul.compress_partition(p)
    return p
end


export coarsen_reservoir_case


"""
    coarsen_reservoir_case(case, coarsedim; kwargs...)

Coarsens the given reservoir case to the specified dimensions.

# Arguments
- `case`: The reservoir case to be coarsened.
- `coarsedim`: The target dimensions for the coarsened reservoir. Can be one of the following:
    - A tuple (nx, ny, nz) specifying the number of coarse blocks in each dimension.
    - An integer specifying the total number of desired coarse blocks.
    - Or a vector specifying the partition directly.

# Keyword Arguments
- `method`: The method to use for partitioning. Defaults to `missing`.
- `partitioner_arg`: A named tuple of arguments to be passed to the partitioner.
- `setup_arg`: A named tuple of arguments to be passed to `coarsen_reservoir_model`.
- `state_arg`: A named tuple of arguments to be passed to the state coarsening function.

# Returns
- A coarsened version of the reservoir case.

"""
function coarsen_reservoir_case(case, coarsedim;
        method = missing,
        partitioner_arg = NamedTuple(),
        setup_arg = NamedTuple(),
        state_arg = NamedTuple()
    )
    if coarsedim isa Vector
        p = coarsedim
    else
        p = partition_reservoir(case, coarsedim, method; partitioner_arg...)
    end
    (; model, forces, dt, parameters, state0) = case
    coarse_model, coarse_parameters = coarsen_reservoir_model(model, p; setup_arg...)
    coarse_state0 = coarsen_reservoir_state(coarse_model, model, state0; state_arg...)
    coarse_forces = coarsen_reservoir_forces(forces, coarse_model, model)
    coarse_dt = deepcopy(dt)
    return JutulCase(coarse_model, coarse_dt, coarse_forces,
        parameters = coarse_parameters,
        state0 = coarse_state0,
        start_date = case.start_date,
        termination_criterion = case.termination_criterion
    )
end

function coarsen_reservoir_forces(forces::AbstractVector, coarse_model, fine_model)
    conv(f) = coarsen_reservoir_forces(f, coarse_model, fine_model)
    # Coarsen unique forces and map back
    fmap = Jutul.unique_forces_and_mapping(forces, ones(length(forces)); eachstep = false)
    coarse_unique_forces = map(conv, fmap.forces)
    return coarse_unique_forces[fmap.timesteps_to_forces]
end

function coarsen_reservoir_forces(forces, coarse_model, fine_model)
    c_forces = deepcopy(forces)
    for (k, f) in pairs(c_forces)
        sub = OrderedDict{Symbol, Any}()
        for (fk, fv) in pairs(f)
            sub[fk] = coarsen_reservoir_force(Val(fk), fv, coarse_model, fine_model, k)
        end
        c_forces[k] = NamedTuple(sub)
    end
    return c_forces
end

function coarsen_reservoir_force(::Val{T}, ::Nothing, coarse_model, fine_model, submodel_key) where T
    return nothing
end

function coarsen_reservoir_force(::Val{T}, f::Any, coarse_model, fine_model, submodel_key) where T
    println("No coarsening defined for force of type $T, returning fine force")
    return deepcopy(f)
end

function coarsen_reservoir_force(::Val{:control}, f, coarse_model, fine_model, submodel_key)
    return deepcopy(f)
end

function coarsen_reservoir_force(::Val{:limits}, f, coarse_model, fine_model, submodel_key)
    return deepcopy(f)
end

function coarsen_reservoir_force(::Val{:bc}, f::AbstractVector{<:FlowBoundaryCondition}, coarse_model, fine_model, submodel_key)
    if isempty(f)
        return deepcopy(f)
    end

    coarse_reservoir = reservoir_domain(coarse_model)
    fine_reservoir = reservoir_domain(fine_model)
    partition = physical_representation(coarse_reservoir).partition

    grouped = OrderedDict{Int, Vector{FlowBoundaryCondition}}()
    for bc in f
        fine_cell = Jutul.full_cell(bc.cell, global_map(fine_model))
        coarse_cell = partition[fine_cell]
        push!(get!(grouped, coarse_cell, FlowBoundaryCondition[]), bc)
    end

    coarse_bc = FlowBoundaryCondition[]
    for (coarse_cell, bcs) in grouped
        first_bc = first(bcs)
        pressure = mean(getfield.(bcs, :pressure))
        temperature = mean(getfield.(bcs, :temperature))
        trans_flow = sum(getfield.(bcs, :trans_flow))
        trans_thermal = sum(getfield.(bcs, :trans_thermal))
        fractional_flow = first_bc.fractional_flow
        density = first_bc.density
        enthalpy = first_bc.enthalpy

        push!(coarse_bc, FlowBoundaryCondition(
            coarse_cell,
            pressure,
            temperature;
            trans_flow = trans_flow,
            trans_thermal = trans_thermal,
            fractional_flow = fractional_flow,
            density = density,
            enthalpy = enthalpy,
        ))
    end

    return coarse_bc
end

function coarsen_reservoir_force(::Val{:mask}, f::PerforationMask, coarse_model, fine_model, submodel_key)
    res = reservoir_domain(coarse_model)
    p = physical_representation(res).partition
    vals = f.values
    perf_coarse = physical_representation(coarse_model[submodel_key]).perforations
    perf_fine = physical_representation(fine_model[submodel_key]).perforations
    nperf_coarse = length(perf_coarse.self)
    new_vals = zeros(nperf_coarse)
    new_vals_num = zeros(Int, nperf_coarse)
    # We average the mask values for all fine perforations mapping to the same coarse perforation
    for (fine_idx, res_cell) in enumerate(perf_fine.reservoir)
        part_perf = p[res_cell]
        idx = findfirst(isequal(part_perf), perf_coarse.reservoir)
        new_vals[idx] += vals[fine_idx]
        new_vals_num[idx] += 1
    end
    new_vals = new_vals./max.(new_vals_num, 1)
    for v in new_vals
        if v < 0.0
            @warn "Coarsened perforation mask has negative values, something is wrong."
        end
    end
    return PerforationMask(new_vals)
end
