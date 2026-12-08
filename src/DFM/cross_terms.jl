abstract type AbstractMatrixFromFractureCT <: Jutul.AdditiveCrossTerm end

Jutul.symmetry(::AbstractMatrixFromFractureCT) = Jutul.CTSkewSymmetry()

function Jutul.cross_term_entities(ct::AbstractMatrixFromFractureCT, eq::ConservationLaw, model)
    return ct.matrix_cells
end

function Jutul.cross_term_entities_source(ct::AbstractMatrixFromFractureCT, eq::ConservationLaw, model)
    return ct.fracture_cells
end
struct MatrixFromFractureFlowCT{I<:AbstractVector, T<:AbstractVector} <: AbstractMatrixFromFractureCT
    matrix_cells::I
    fracture_cells::I
end

function MatrixFromFractureFlowCT(matrix_cells::Vector{Int}, fracture_cells::Vector{Int})
    return MatrixFromFractureFlowCT{Vector{Int}, Vector{Float64}}(matrix_cells, fracture_cells)
end

function Base.show(io::IO, d::MatrixFromFractureFlowCT)
    n = length(d.matrix_cells)
    print(io, "MatrixFromFractureFlowCT ($n connections)")
end

"""
    update_cross_term_in_entity!(out, i,
    state_t, state0_t,
    state_s, state0_s,
    model_t, model_s,
    ct::MatrixFromFractureFlowCT, eq, dt, ldisc = local_discretization(ct, i))

Update the component mass flux from a matrix cell into a fracture cell. The
matrix and fracture are both porous media with the same system and primary
variables, so the connection is treated as a two-point face between the two
cells and the component fluxes are computed with the same function as the flux
over internal faces of the reservoir (`component_mass_fluxes!`). This gives the
same upwinding of properties and secondary variables as within each domain for
any fluid system.
"""
function update_cross_term_in_entity!(out, i,
    state_t, state0_t,
    state_s, state0_s, 
    model_t, model_s,
    ct::MatrixFromFractureFlowCT, eq, dt, ldisc = local_discretization(ct, i))

    state = fracture_matrix_connection_state(ct, i, state_t, state_s)
    kgrad, upw = fracture_matrix_connection_discretization()
    q = zero(Jutul.flux_vector_type(eq, Val(eltype(out))))
    q = component_mass_fluxes!(q, 1, state, model_t, Jutul.flux_type(eq), kgrad, upw)
    for c in eachindex(q)
        out[c] = q[c]
    end
    return out
end

"""
    fracture_matrix_connection_discretization()

Two-point gradient and upwind operators for a fracture-matrix connection seen as
a face between local cell 1 (matrix) and local cell 2 (fracture), see
[`FractureMatrixConnectionState`](@ref).
"""
@inline function fracture_matrix_connection_discretization()
    return (TPFA(1, 2, 1), SPU(1, 2))
end

"""
    fracture_matrix_connection_state(ct, i, state_m, state_f)

Set up the two-cell [`FractureMatrixConnectionState`](@ref) for connection `i`
of a matrix-fracture cross term.
"""
@inline function fracture_matrix_connection_state(ct, i, state_m, state_f)
    @inbounds begin
        matrix_cell = ct.matrix_cells[i]
        fracture_cell = ct.fracture_cells[i]
        T = state_f.FractureMatrixTransmissibility[i]
        gdz = state_f.FractureMatrixGravityDifference[i]
        if haskey(state_f, :FractureMatrixThermalConductivity)
            T_th = state_f.FractureMatrixThermalConductivity[i]
        else
            T_th = zero(T)
        end
        if haskey(state_m, :PermeabilityMultiplier)
            # Only the matrix multiplier applies to the connection
            T *= state_m.PermeabilityMultiplier[matrix_cell]
        end
    end
    return FractureMatrixConnectionState(state_m, state_f, matrix_cell, fracture_cell, T, gdz, T_th)
end

"""
    FractureMatrixConnectionState(matrix, fracture, matrix_cell, fracture_cell, T, gdz, T_th)

View of the matrix and fracture states that makes a fracture-matrix connection
look like a single face between two cells of one state: local cell 1 is the
matrix cell and local cell 2 is the fracture cell. Cell values are read from the
state of the corresponding domain, while the face values (transmissibility,
gravity difference and thermal conductivity) are those of the connection. This
lets the connection use the same flux functions as the internal faces of the
reservoir.
"""
struct FractureMatrixConnectionState{M, F, R}
    matrix::M
    fracture::F
    matrix_cell::Int
    fracture_cell::Int
    T::R
    gdz::R
    T_th::R
    function FractureMatrixConnectionState(matrix::M, fracture::F, matrix_cell, fracture_cell, T, gdz, T_th) where {M, F}
        T, gdz, T_th = promote(T, gdz, T_th)
        return new{M, F, typeof(T)}(matrix, fracture, matrix_cell, fracture_cell, T, gdz, T_th)
    end
end

# Face values that are not defined for the connection. Diffusion is not
# included in the connection, and the permeability multiplier of the matrix is
# already included in the transmissibility.
const FRACTURE_MATRIX_EXCLUDED_KEYS = (
    :PermeabilityMultiplier,
    :LiquidDiffusivities,
    :VaporDiffusivities,
    :AqueousDiffusivities,
)

const FRACTURE_MATRIX_FACE_KEYS = (
    :Transmissibilities,
    :TwoPointGravityDifference,
    :RockThermalConductivities,
    :FluidThermalConductivities,
)

Base.getproperty(s::FractureMatrixConnectionState, k::Symbol) = s[k]

@inline function Base.getindex(s::FractureMatrixConnectionState, k::Symbol)
    if k == :Transmissibilities
        return (getfield(s, :T), )
    elseif k == :TwoPointGravityDifference
        return (getfield(s, :gdz), )
    elseif k == :RockThermalConductivities
        # The connection conductivity includes both rock and fluid
        return (getfield(s, :T_th), )
    elseif k == :FluidThermalConductivities
        return ZeroFaceValues()
    else
        m = getfield(s, :matrix)[k]
        f = getfield(s, :fracture)[k]
        return FractureMatrixCellValues(m, f, getfield(s, :matrix_cell), getfield(s, :fracture_cell))
    end
end

function Base.haskey(s::FractureMatrixConnectionState, k::Symbol)
    if k in FRACTURE_MATRIX_FACE_KEYS
        return true
    elseif k in FRACTURE_MATRIX_EXCLUDED_KEYS
        return false
    else
        return haskey(getfield(s, :matrix), k) && haskey(getfield(s, :fracture), k)
    end
end

struct ZeroFaceValues end

Base.getindex(::ZeroFaceValues, i...) = 0.0

"""
    FractureMatrixCellValues(matrix, fracture, matrix_cell, fracture_cell)

Cell values of a [`FractureMatrixConnectionState`](@ref): a vector of length
two, or a matrix with two columns, where entry 1 is the value in the matrix
cell and entry 2 the value in the fracture cell.
"""
struct FractureMatrixCellValues{T, N, M, F} <: AbstractArray{T, N}
    matrix::M
    fracture::F
    matrix_cell::Int
    fracture_cell::Int
end

function FractureMatrixCellValues(matrix::AbstractArray{<:Any, N}, fracture::AbstractArray{<:Any, N}, matrix_cell, fracture_cell) where N
    T = promote_type(eltype(matrix), eltype(fracture))
    return FractureMatrixCellValues{T, N, typeof(matrix), typeof(fracture)}(matrix, fracture, matrix_cell, fracture_cell)
end

Base.size(v::FractureMatrixCellValues{<:Any, 1}) = (2, )
Base.size(v::FractureMatrixCellValues{<:Any, 2}) = (size(v.matrix, 1), 2)

# Both values are read and promoted so that the result has the same type for
# both cells. The element type of the state arrays cannot be used for this, as
# it does not match the values during sparsity detection.
Base.@propagate_inbounds function Base.getindex(v::FractureMatrixCellValues{<:Any, 1}, cell::Int)
    x_m, x_f = promote(v.matrix[v.matrix_cell], v.fracture[v.fracture_cell])
    return ifelse(cell == 1, x_m, x_f)
end

Base.@propagate_inbounds function Base.getindex(v::FractureMatrixCellValues{<:Any, 2}, i::Int, cell::Int)
    x_m, x_f = promote(v.matrix[i, v.matrix_cell], v.fracture[i, v.fracture_cell])
    return ifelse(cell == 1, x_m, x_f)
end

function Jutul.subcrossterm(ct::MatrixFromFractureFlowCT, ctp, m_t, m_s, map_res::Jutul.FiniteVolumeGlobalMap, ::Jutul.TrivialGlobalMap, partition)
    mc, fc = matrix_fracture_subcrossterm_cells(ct, map_res)
    return MatrixFromFractureFlowCT(mc, fc)
end

struct MatrixFromFractureThermalCT{I<:AbstractVector, T<:AbstractVector} <: AbstractMatrixFromFractureCT
    matrix_cells::I
    fracture_cells::I
end

function MatrixFromFractureThermalCT(matrix_cells::Vector{Int}, fracture_cells::Vector{Int})
    return MatrixFromFractureThermalCT{Vector{Int}, Vector{Float64}}(matrix_cells, fracture_cells)
end

function Base.show(io::IO, d::MatrixFromFractureThermalCT)
    n = length(d.matrix_cells)
    print(io, "MatrixFromFractureThermalCT ($n connections)")
end

"""
    update_cross_term_in_entity!(out, i,
    state_t, state0_t,
    state_s, state0_s,
    model_t, model_s,
    ct::MatrixFromFractureThermalCT, eq, dt, ldisc = local_discretization(ct, i))

Update the energy flux from a matrix cell into a fracture cell, using the same
energy flux as over internal faces of the reservoir (`energy_flux`). The
conductive part uses the fracture-matrix thermal conductivity of the connection,
which includes both rock and fluid.
"""
function update_cross_term_in_entity!(out, i,
    state_t, state0_t,
    state_s, state0_s, 
    model_t, model_s,
    ct::MatrixFromFractureThermalCT, eq, dt, ldisc = local_discretization(ct, i))

    state = fracture_matrix_connection_state(ct, i, state_t, state_s)
    kgrad, upw = fracture_matrix_connection_discretization()
    out[] = energy_flux(1, state, model_t, kgrad, upw, Jutul.flux_type(eq), eq)
    return out
end

function Jutul.subcrossterm(ct::MatrixFromFractureThermalCT, ctp, m_t, m_s, map_res::Jutul.FiniteVolumeGlobalMap, ::Jutul.TrivialGlobalMap, partition)
    mc, fc = matrix_fracture_subcrossterm_cells(ct, map_res)
    return MatrixFromFractureThermalCT(mc, fc)
end

"""
    matrix_fracture_subcrossterm_cells(ct, map_res)

Matrix and fracture cells of a matrix-fracture cross term for a subdomain of the
reservoir with global map `map_res`. The fracture model is included as a whole
in a subdomain (as wells are), so all connections are kept in their original
order: the connection parameters of the fracture model are indexed by
connection. Only the matrix cells are renumbered, and these must all be interior
cells of the subdomain.
"""
function matrix_fracture_subcrossterm_cells(ct::AbstractMatrixFromFractureCT, map_res::Jutul.FiniteVolumeGlobalMap)
    mc = map(ct.matrix_cells) do c
        c_l = get(map_res.global_to_local, c, nothing)
        if isnothing(c_l) || isnothing(Jutul.interior_cell(c_l, map_res))
            error("Matrix cell $c connected to a fracture is not an interior cell of the subdomain. All matrix cells connected to fractures must be in the same subdomain as the fractures.")
        end
        c_l
    end
    return (mc, copy(ct.fracture_cells))
end

struct FracturesFromWellFlowCT{I<:AbstractVector} <: AbstractReservoirFromWellCT
    fracture_cells::I
    well_cells::I
end

function Jutul.cross_term_entities(ct::FracturesFromWellFlowCT, eq::ConservationLaw, model)
    return ct.fracture_cells
end

# Jutul.can_impact_cross_term(force_t::PerforationMask, cross_term::AbstractReservoirFromWellCT) = true

function update_cross_term_in_entity!(out, i,
    state_t, state0_t,
    state_s, state0_s, 
    model_t, model_s,
    ct::FracturesFromWellFlowCT, eq, dt, ldisc = local_discretization(ct, i))
    sys = model_t.system
    rhoS = reference_densities(sys)
    conn = cross_term_perforation_get_fracture_conn(ct, i, state_s, state_t)
    # Call smaller interface that is easy to specialize
    if haskey(state_s, :MassFractions)
        error("FractureFromWellFlowCT currently only supports multisegment wells.")
    else
        @inbounds multisegment_well_perforation_flux!(out, sys, state_t, state_s, rhoS, conn)
    end
    return out
end

function cross_term_perforation_get_fracture_conn(ct, i, state_s, state_t)
    @inbounds begin 
        fracture_cell = ct.fracture_cells[i]
        well_cell = ct.well_cells[i]
        WI = state_s.FractureWellIndices[i]
        gdz = state_s.PerforationGravityDifference[i]
        p_well = state_s.Pressure
        p_res = state_t.Pressure
        dp = p_well[well_cell] - p_res[fracture_cell]
    end

    # Wrap the key connection data in tuple for easy extension later
    conn = (
        dp = dp,
        WI = WI,
        gdz = gdz,
        well = well_cell,
        perforation = i,
        reservoir = fracture_cell
    )
    return conn
end

struct FracturesFromWellThermalCT{I<:AbstractVector} <: AbstractReservoirFromWellCT
    fracture_cells::I
    well_cells::I
end

function Jutul.cross_term_entities(ct::FracturesFromWellThermalCT, eq::ConservationLaw, model)
    return ct.fracture_cells
end

function update_cross_term_in_entity!(out, i,
    state_res, state0_res,
    state_well, state0_well, 
    model_res, model_well,
    ct::FracturesFromWellThermalCT, eq, dt, ldisc = local_discretization(ct, i))
    # Unpack properties
    sys = model_res.system
    nph = number_of_phases(sys)
    @inbounds begin 
        fracture_cell = ct.fracture_cells[i]
        well_cell = ct.well_cells[i]
        WI = state_well.FractureWellIndices[i]
        WIth = state_well.FractureWellIndicesThermal[i]
        gdz = state_well.PerforationGravityDifference[i]
        p_well = state_well.Pressure
        p_res = state_res.Pressure
        dp = p_well[well_cell] - p_res[fracture_cell]
        conn = (
            dp = dp,
            WI = WI,
            WIth = WIth,
            gdz = gdz,
            well = well_cell,
            perforation = i,
            reservoir = fracture_cell
        )
    end

    λ_t = sum(perforation_reservoir_mobilities(state_res, state_well, sys, fracture_cell, well_cell))
    qh = perforation_phase_thermal_flux(λ_t, conn, state_res, state_well, nph)
    if eq isa ConservationLaw{:TotalEnergy}
        # Account for the upwinded potential energy of the mass crossing the
        # perforation.
        qh += perforation_potential_energy_flux(λ_t, conn, state_res, state_well, nph)
    end
    out[] = qh

end
