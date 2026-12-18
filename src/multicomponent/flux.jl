@inline function component_mass_fluxes!(q, face, state, model::SimulationModel{<:Any, <:CompositionalSystem, <:Any, <:Any}, flux_type, kgrad, upw)
    sys = model.system
    aqua = Val(has_other_phase(sys))
    component_count = Val(MultiComponentFlash.number_of_components(sys.equation_of_state))
    ph_ix = phase_indices(sys)

    phases = eachphase(model.system)
    dpot = darcy_permeability_potential_differences(face, state, model, flux_type, kgrad, upw, phases)
    q = two_point_component_mass_fluxes!(q, state, state, model, upw, dpot)

    Dl = phase_diffusivities(state, LiquidPhase())
    Dv = phase_diffusivities(state, VaporPhase())
    return add_diffusive_component_flux(q, Dl, Dv, face, state, model, kgrad, component_count)
end

"""
    two_point_component_mass_fluxes!(q, state_l, state_r, model::CompositionalModel, upw, dpot)

Advective component mass fluxes for a compositional model over a connection
between cell `upw.left` of `state_l` and cell `upw.right` of `state_r`.
Diffusion is not included.
"""
@inline function two_point_component_mass_fluxes!(q, state_l, state_r, model::SimulationModel{<:Any, <:CompositionalSystem, <:Any, <:Any}, upw, dpot)
    sys = model.system
    aqua = Val(has_other_phase(sys))
    component_count = Val(MultiComponentFlash.number_of_components(sys.equation_of_state))
    ph_ix = phase_indices(sys)
    phases = eachphase(sys)
    mass_fluxes = two_point_phase_mass_fluxes(state_l, state_r, model, upw, dpot, phases)
    X = (state_l.LiquidMassFractions, state_r.LiquidMassFractions)
    Y = (state_l.VaporMassFractions, state_r.VaporMassFractions)
    return compositional_fluxes!(q, X, Y, mass_fluxes, dpot, upw, aqua, ph_ix, component_count)
end

@inline function compositional_fluxes!(q, X, Y, mass_fluxes, dpot, upw, ::Val{false},
        phase_ix, component_count)
    l, v = phase_ix
    return inner_compositional!(q, X, Y, mass_fluxes[l], mass_fluxes[v], dpot[l], dpot[v], upw, component_count)
end

@inline function compositional_fluxes!(q, X, Y, mass_fluxes, dpot, upw, ::Val{true},
        phase_ix, component_count::Val{N}) where N
    a, l, v = phase_ix
    q = inner_compositional!(q, X, Y, mass_fluxes[l], mass_fluxes[v], dpot[l], dpot[v], upw, component_count)
    return setindex(q, mass_fluxes[a], N + 1)
end

@inline function inner_compositional!(q::StaticVector, X::AbstractMatrix, Y::AbstractMatrix, q_l, q_v, dpot_l, dpot_v, upw, component_count)
    # Mass fractions from a single state
    return inner_compositional!(q, (X, X), (Y, Y), q_l, q_v, dpot_l, dpot_v, upw, component_count)
end

@inline function inner_compositional!(q::StaticVector, X::Tuple, Y::Tuple, q_l, q_v, dpot_l, dpot_v, upw, ::Val{N}) where N
    # X and Y are (left, right) pairs of mass fraction matrices.
    # Static component indices avoid SVector copies and large GPU local-memory buffers.
    X_l, X_r = X
    Y_l, Y_r = Y
    return map(q, eachindex(q)) do q_i, i
        if i <= N
            X_f = phase_upwind(upw, X_l, X_r, i, dpot_l)
            Y_f = phase_upwind(upw, Y_l, Y_r, i, dpot_v)
            oftype(q_i, q_l*X_f + q_v*Y_f)
        else
            q_i
        end
    end
end

function add_diffusive_component_flux(q, ::Nothing, ::Nothing, face, state, model, grad, component_count)
    return q
end

function add_diffusive_component_flux(q, Dl, Dv, face, state, model, grad, component_count)
    sys = model.system
    masses = MultiComponentFlash.molar_masses(sys.equation_of_state)
    liquid = state.LiquidMassFractions
    vapor = state.VaporMassFractions
    S = state.Saturations
    ρ = state.PhaseMassDensities
    q = add_phase_diffusive_component_flux(q, Dl, face, grad, S, ρ,
        liquid, liquid_phase_index(sys), masses, component_count)
    q = add_phase_diffusive_component_flux(q, Dv, face, grad, S, ρ,
        vapor, vapor_phase_index(sys), masses, component_count)
    return q
end

function add_phase_diffusive_component_flux(q, ::Nothing, face, grad, S, ρ, fractions, phase, masses, component_count::Val)
    return q
end

@inline function mass_to_mole_fractions(X, masses, cell, ::Val{N}) where N
    amounts = SVector{N}(ntuple(i -> @inbounds(X[i, cell]/masses[i]), Val(N)))
    return amounts/sum(amounts)
end

@inline diffusive_mole_fraction_accessor(X, masses, grad, count) =
    cell -> mass_to_mole_fractions(X, masses, cell, count)

@inline function diffusive_mole_fraction_accessor(X, masses, grad::TPFA, count)
    # Convert once per cell on a two-point face, rather than once per component.
    left, right = Jutul.cell_pair(grad)
    x_left = mass_to_mole_fractions(X, masses, left, count)
    x_right = mass_to_mole_fractions(X, masses, right, count)
    return cell -> if cell == left
        x_left
    else
        x_right
    end
end

@inline function add_phase_diffusive_component_flux(q::StaticVector, D::AbstractMatrix, face, grad, S, ρ, mass_fractions::AbstractMatrix, phase, masses, ::Val{N}) where N
    fractions = diffusive_mole_fraction_accessor(mass_fractions, masses, grad, Val(N))
    molar_density = phase_diffusive_molar_density(ρ, phase, S, grad, fractions, masses)
    return map(q, eachindex(q)) do q_i, i
        @inbounds if i <= N
            fraction = cell -> fractions(cell)[i]
            molar_flux = -D[i, face]*molar_density*gradient(fraction, grad)
            oftype(q_i, q_i + masses[i]*molar_flux)
        else
            q_i
        end
    end
end

function phase_diffusive_molar_density(ρ, phase, S, grad, fractions, masses)
    density = cell -> @inbounds ρ[phase, cell]/dot(masses, fractions(cell))
    left, right = Jutul.cell_pair(grad)
    saturation = min(S[phase, left], S[phase, right])
    return saturation*face_average(density, grad)
end
