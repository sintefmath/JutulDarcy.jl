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
matrix and fracture are both porous media with the same system, so the
connection is treated as a two-point connection between the matrix cell (left,
in the matrix state) and the fracture cell (right, in the fracture state). The
fluxes are computed with the same two-point functions as over internal faces of
the reservoir ([`two_point_potential_differences`](@ref) and
[`two_point_component_mass_fluxes!`](@ref)), which gives the same upwinding of
properties and secondary variables as within each domain for any fluid system.
Diffusion is not included.
"""
function update_cross_term_in_entity!(out, i,
    state_t, state0_t,
    state_s, state0_s, 
    model_t, model_s,
    ct::MatrixFromFractureFlowCT, eq, dt, ldisc = local_discretization(ct, i))

    tpfa, upw, T, gΔz = fracture_matrix_connection(ct, i, state_t, state_s)
    dpot = two_point_potential_differences(state_t, state_s, model_t, tpfa, T, gΔz)
    q = zero(Jutul.flux_vector_type(eq, Val(eltype(out))))
    q = two_point_component_mass_fluxes!(q, state_t, state_s, model_t, upw, dpot)
    for c in eachindex(q)
        out[c] = q[c]
    end
    return out
end

"""
    fracture_matrix_connection(ct, i, state_m, state_f)

Two-point discretization of connection `i` of a matrix-fracture cross term, with
the matrix cell to the left and the fracture cell to the right, together with
the transmissibility and gravity difference of the connection. Only the matrix
permeability multiplier applies to the connection.
"""
@inline function fracture_matrix_connection(ct, i, state_m, state_f)
    @inbounds begin
        matrix_cell = ct.matrix_cells[i]
        fracture_cell = ct.fracture_cells[i]
        T = state_f.FractureMatrixTransmissibility[i]
        gΔz = state_f.FractureMatrixGravityDifference[i]
        if haskey(state_m, :PermeabilityMultiplier)
            T *= state_m.PermeabilityMultiplier[matrix_cell]
        end
    end
    tpfa = TPFA(matrix_cell, fracture_cell, 1)
    upw = SPU(matrix_cell, fracture_cell)
    return (tpfa, upw, T, gΔz)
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
two-point energy flux as over internal faces of the reservoir
([`two_point_energy_flux`](@ref)), with the matrix state on the left and the
fracture state on the right. The conductive part uses the fracture-matrix thermal
conductivity of the connection, which includes both rock and fluid.
"""
function update_cross_term_in_entity!(out, i,
    state_t, state0_t,
    state_s, state0_s, 
    model_t, model_s,
    ct::MatrixFromFractureThermalCT, eq, dt, ldisc = local_discretization(ct, i))

    tpfa, upw, T, gΔz = fracture_matrix_connection(ct, i, state_t, state_s)
    T_th = state_s.FractureMatrixThermalConductivity[i]
    dpot = two_point_potential_differences(state_t, state_s, model_t, tpfa, T, gΔz)
    mass_fluxes = two_point_phase_mass_fluxes(state_t, state_s, model_t, upw, dpot)
    out[] = two_point_energy_flux(state_t, state_s, model_t, tpfa, upw, mass_fluxes, T_th, nothing, eq)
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
