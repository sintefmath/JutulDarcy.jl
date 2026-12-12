const EnergyConservationLaw = Union{
    ConservationLaw{:TotalThermalEnergy, <:Any},
    ConservationLaw{:TotalEnergy, <:Any}
}

@inline function Jutul.face_flux!(Q, left, right, face, face_sign, eq::EnergyConservationLaw, state, model, dt, flow_disc::TwoPointPotentialFlowHardCoded)
    # Specific version for tpfa flux
    # TODO: Add general version for thermal
    grad = TPFA(left, right, face_sign)
    upw = SPU(left, right)
    # TODO: This could be inconsistent if we use flux_type for something.
    flux_type = Jutul.flux_type(eq)
    q = energy_flux(face, state, model, grad, upw, flux_type, eq)
    return setindex(Q, q, 1)
end

@inline function Jutul.face_flux!(q_i, face, eq::EnergyConservationLaw, state, model, dt, flow_disc::PotentialFlow, ldisc)
    # Inner version, for generic flux
    kgrad, upw = ldisc.face_disc(face)
    ft = Jutul.flux_type(eq)
    q = energy_flux(face, state, model, kgrad, upw, ft, eq)
    return setindex(q_i, q, 1)
end

function energy_flux(face, state, model, grad, upw, flux_type, eq::ConservationLaw{:TotalThermalEnergy})
    return thermal_heat_flux(face, state, model, grad, upw, flux_type)
end

function energy_flux(face, state, model, grad, upw, flux_type, eq::ConservationLaw{:TotalEnergy})
    # Phase mass fluxes are shared by the thermal and potential energy parts
    mass_fluxes = darcy_phase_mass_fluxes(face, state, model, flux_type, grad, upw)
    λ_f = state.FluidThermalConductivities
    λ_fluid(α) = @inbounds λ_f[α, face]
    λ_rock = state.RockThermalConductivities[face]
    return two_point_energy_flux(state, state, model, grad, upw, mass_fluxes, λ_rock, λ_fluid, eq)
end

"""
    potential_energy_flux(face, state, model, grad, upw, flux_type)

Advective flux of gravitational potential energy over a face, i.e. the sum
over phases of the phase mass flux times the upwinded potential energy per unit
mass (see [`UnitPotentialEnergy`](@ref)).
"""
function potential_energy_flux(face, state, model, grad, upw, flux_type)
    mass_fluxes = darcy_phase_mass_fluxes(face, state, model, flux_type, grad, upw)
    return two_point_potential_energy_flux(state, state, upw, mass_fluxes)
end

"""
    two_point_potential_energy_flux(state_l, state_r, upw, mass_fluxes)

Advective flux of gravitational potential energy over a connection between cell
`upw.left` of `state_l` and cell `upw.right` of `state_r`, for the given phase
mass fluxes.
"""
@inline function two_point_potential_energy_flux(state_l, state_r, upw, mass_fluxes)
    Φ_l = state_l.UnitPotentialEnergy
    Φ_r = state_r.UnitPotentialEnergy
    q = zero(eltype(mass_fluxes))
    for F_α in mass_fluxes
        q += F_α*two_point_cell_upwind(upw, Φ_l, Φ_r, F_α)
    end
    return q
end

"""
    thermal_heat_flux(face, state, model, grad, upw, flux_type)

Calculate the thermal heat flux for a given face in a thermal model.

# Arguments
- `face`: The face for which the heat flux is being calculated.
- `state`: The current state of the system.
- `model`: The thermal model being used.
- `grad`: The gradient operator.
- `upw`: Upwind scheme operator.
- `flux_type`: The type of flux calculation to be used.

# Returns
- The calculated thermal heat flux for the given face.
"""
function thermal_heat_flux(face, state, model, grad, upw, flux_type)
    mass_fluxes = darcy_phase_mass_fluxes(face, state, model, flux_type, grad, upw)
    λ_f = state.FluidThermalConductivities
    λ_fluid(α) = @inbounds λ_f[α, face]
    λ_rock = state.RockThermalConductivities[face]
    return two_point_thermal_heat_flux(state, state, model, grad, upw, mass_fluxes, λ_rock, λ_fluid)
end

"""
    two_point_thermal_heat_flux(state_l, state_r, model, grad, upw, mass_fluxes, λ_rock, λ_fluid)

Thermal heat flux (convection and conduction) over a connection between cell
`upw.left` of `state_l` and cell `upw.right` of `state_r`, for the given phase
mass fluxes. The conductivity is `λ_rock` plus the saturation-weighted fluid
conductivities `λ_fluid(α)` of each phase `α`. Pass `λ_fluid = nothing` to use
`λ_rock` as the total conductivity.
"""
@inline function two_point_thermal_heat_flux(state_l, state_r, model, grad, upw, mass_fluxes, λ_rock, λ_fluid)
    H_l = state_l.FluidEnthalpy
    H_r = state_r.FluidEnthalpy
    nph = number_of_phases(model.system)

    convective_flux = 0.0
    for α in 1:nph
        F_α = mass_fluxes[α]
        H_face_α = phase_upwind(upw, H_l, H_r, α, F_α)
        convective_flux += H_face_α*F_α
    end

    λ_total = λ_rock
    if !isnothing(λ_fluid)
        S_l = state_l.Saturations
        S_r = state_r.Saturations
        for α in 1:nph
            λ_total += λ_fluid(α)*two_point_phase_face_average(S_l, S_r, grad, α)
        end
    end
    conductive_flux = -λ_total*two_point_gradient(state_l.Temperature, state_r.Temperature, grad)
    return conductive_flux + convective_flux
end

"""
    two_point_energy_flux(state_l, state_r, model, grad, upw, mass_fluxes, λ_rock, λ_fluid, eq)

Energy flux over a connection between cell `upw.left` of `state_l` and cell
`upw.right` of `state_r`, see [`two_point_thermal_heat_flux`](@ref). For the
total energy formulation the potential energy flux is included.
"""
@inline function two_point_energy_flux(state_l, state_r, model, grad, upw, mass_fluxes, λ_rock, λ_fluid, eq::ConservationLaw{:TotalThermalEnergy})
    return two_point_thermal_heat_flux(state_l, state_r, model, grad, upw, mass_fluxes, λ_rock, λ_fluid)
end

@inline function two_point_energy_flux(state_l, state_r, model, grad, upw, mass_fluxes, λ_rock, λ_fluid, eq::ConservationLaw{:TotalEnergy})
    q = two_point_thermal_heat_flux(state_l, state_r, model, grad, upw, mass_fluxes, λ_rock, λ_fluid)
    return q + two_point_potential_energy_flux(state_l, state_r, upw, mass_fluxes)
end


"""
    Jutul.convergence_criterion(model, storage, eq::ConservationLaw{:TotalThermalEnergy}, eq_s, r; dt = 1.0, update_report = missing)

Calculate the convergence criterion for the total thermal energy conservation
law. The same criterion is used for the `:TotalEnergy` formulation.

# Arguments
- `model`: The model object containing the simulation parameters and state.
- `storage`: The storage object used to keep track of intermediate results.
- `eq::ConservationLaw{:TotalThermalEnergy}`: The conservation law for total thermal energy.
- `eq_s`: The storage of the conservation law equation.
- `r`: The residual of the conservation law equation.
- `dt`: The time step size in seconds (default is 1.0).
- `update_report`: An optional argument for updating the report (default is `missing`).

# Returns
- The convergence criterion values for the total thermal energy conservation law (maximum).
"""
function Jutul.convergence_criterion(model, storage, eq::EnergyConservationLaw, eq_s, r; dt = 1.0, update_report = missing)
    M = global_map(model.domain)
    # Note: The total energy formulation is also scaled by the thermal energy,
    # as the potential energy depends on the choice of datum and can be zero or
    # negative.
    E0 = Jutul.active_view(storage.state0.TotalThermalEnergy, M;
        for_variables = false)
    residual = Jutul.matrix_row_view(r, 1)
    Etot = sum(value, E0)
    eb = abs(sum(value, residual))*dt/Etot
    normalized_energy(residual, total_energy) =
        dt*abs(value(residual))/value(total_energy)
    cnv = mapreduce(normalized_energy, max, residual, E0)
    ΔT = temperature_increment(model, storage.state, update_report)

    return (
        CNV = (errors = (cnv, ), names = ("Max", )),
        EB = (errors = (eb, ), names = ("Energy balance", )), 
        increment_dT = (errors = (ΔT, ), names = ("ΔT", )),
        )
end

function temperature_increment(model, state, update_report)
    t_report = update_report[:Temperature]
    if haskey(t_report, :max)
        v = t_report.max
    else
        v = 1.0
    end
    return v
end

function temperature_increment(model, state, update_report::Missing)
    return 1.0
end
