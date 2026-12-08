@inline function Jutul.face_flux!(q_i, left, right, face, face_sign, eq::ConservationLaw{:TotalMasses, <:Any}, state, model::DarcyFlowModel, dt, flow_disc::TwoPointPotentialFlowHardCoded)
    # Specific version for tpfa flux
    kgrad = TPFA(left, right, face_sign)
    upw = SPU(left, right)
    ft = Jutul.flux_type(eq)
    return @inbounds component_mass_fluxes!(q_i, face, state, model, ft, kgrad, upw)
end

@inline function Jutul.face_flux!(q_i, face, eq::ConservationLaw{:TotalMasses, <:Any}, state, model::DarcyFlowModel, dt, flow_disc::PotentialFlow, ldisc)
    # Inner version, for generic flux
    kgrad, upw = ldisc.face_disc(face)
    ft = Jutul.flux_type(eq)
    return @inbounds component_mass_fluxes!(q_i, face, state, model, ft, kgrad, upw)
end

@inline function component_mass_fluxes!(q, face, state, model, flux_type, kgrad, upw)
    dpot = darcy_permeability_potential_differences(face, state, model, flux_type, kgrad, upw)
    return two_point_component_mass_fluxes!(q, state, state, model, upw, dpot)
end

"""
    two_point_component_mass_fluxes!(q, state_l, state_r, model, upw, dpot)

Advective component mass fluxes over a connection between cell `upw.left` of
`state_l` and cell `upw.right` of `state_r`, for the phase potential differences
`dpot` (see [`two_point_potential_differences`](@ref)). For an internal face both
states are the same. Upwinded quantities are only read on the upwind side.
Should return a `StaticVector` with one entry per component.
"""
@inline function two_point_component_mass_fluxes!(q, state_l, state_r, model, upw, dpot)
    phase_fluxes = two_point_phase_mass_fluxes(state_l, state_r, model, upw, dpot)
    for ph in eachindex(phase_fluxes)
        q_ph = phase_fluxes[ph]
        @inbounds q = setindex(q, q_ph, ph)
    end
    return q
end

"""
    two_point_phase_mass_fluxes(state_l, state_r, model, upw, dpot, phases = eachphase(model.system))

Phase mass fluxes over a connection between cell `upw.left` of `state_l` and
cell `upw.right` of `state_r` for the phase potential differences `dpot`.
"""
@inline function two_point_phase_mass_fluxes(state_l, state_r, model, upw, dpot, phases = eachphase(model.system))
    F(phase) = two_point_phase_mass_flux(state_l, state_r, phase, upw, dpot[phase])
    return map(F, phases)
end

@inline function darcy_phase_mass_fluxes(face, state, model, flux_type, kgrad, upw, phases = eachphase(model.system))
    dpot = darcy_permeability_potential_differences(face, state, model, flux_type, kgrad, upw, phases)
    return darcy_phase_mass_fluxes(face, state, model, flux_type, kgrad, upw, phases, dpot)
end

@inline function darcy_phase_mass_fluxes(face, state, model, flux_type, kgrad, upw, phases, dpot)
    F(phase) = darcy_phase_mass_flux(face, phase, state, model, flux_type, kgrad, upw, dpot[phase])
    return map(
        F,
        phases
    )
end

@inline function darcy_phase_mass_flux(face, phase, state, model, flux_type, kgrad, upw, Q = missing)
    if ismissing(Q)
        Q = darcy_permeability_potential_differences(face, state, model, flux_type, kgrad, upw, phase)[1]
    end
    return two_point_phase_mass_flux(state, state, phase, upw, Q)
end

"""
    two_point_phase_mass_flux(state_l, state_r, phase, upw, Q)

Mass flux of `phase` for the potential difference `Q` over a connection between
cell `upw.left` of `state_l` and cell `upw.right` of `state_r`. For an internal
face both states are the same. The mass mobility is taken from the upwind side.
"""
@inline function two_point_phase_mass_flux(state_l, state_r, phase, upw, Q)
    if haskey(state_l, :PhaseMassMobilities)
        ρλ_f = phase_upwind(upw, state_l.PhaseMassMobilities, state_r.PhaseMassMobilities, phase, Q)
    else
        rho_l = state_l.PhaseMassDensities
        rho_r = state_r.PhaseMassDensities
        λ_l = state_l.PhaseMobilities
        λ_r = state_r.PhaseMobilities
        F = ((λ, rho), cell) -> @inbounds λ[phase, cell]*rho[phase, cell]
        ρλ_f = two_point_upwind(upw, F, (λ_l, rho_l), (λ_r, rho_r), Q)
    end
    return ρλ_f*Q
end

@inline function darcy_phase_volume_fluxes(face, state, model, flux_type, kgrad, upw, phases = eachphase(model.system))
    dpot = darcy_permeability_potential_differences(face, state, model, flux_type, kgrad, upw, phases)
    return darcy_phase_volume_fluxes(face, state, model, flux_type, kgrad, upw, phases, dpot)
end

@inline function darcy_phase_volume_fluxes(face, state, model, flux_type, kgrad, upw, phases, dpot)
    F(phase) = darcy_phase_volume_flux(face, phase, state, model, flux_type, kgrad, upw, dpot[phase])
    return map(
        F,
        phases
    )
end

@inline function darcy_phase_volume_flux(face, phase, state, model, flux_type, kgrad, upw, Q = missing)
    if ismissing(Q)
        Q = darcy_phase_kgrad_potential(face, phase, state, model, flux_type, kgrad, upw, phase)
    end
    λ = state.PhaseMobilities
    F = cell -> @inbounds λ[phase, cell]
    ρλ_f = upwind(upw, F, Q)
    return ρλ_f*Q
end

@inline function darcy_permeability_potential_differences(
        face,
        state,
        model,
        flux_type,
        kgrad,
        upw,
        phases = eachphase(model.system)
    )
    T_f = effective_transmissibility(state, face, kgrad)
    gΔz = effective_gravity_difference(state, face, kgrad)
    return two_point_potential_differences(state, state, model, kgrad, T_f, gΔz, phases)
end

"""
    two_point_potential_differences(state_l, state_r, model, tpfa, T_f, gΔz, phases = eachphase(model.system))

Phase potential differences times transmissibility `T_f` over a connection
between cell `tpfa.left` of `state_l` and cell `tpfa.right` of `state_r`, with
gravity difference `gΔz`. For an internal face both states are the same.
"""
@inline function two_point_potential_differences(state_l, state_r, model, tpfa::TPFA, T_f, gΔz, phases = eachphase(model.system))
    pc_l, ref_index = capillary_pressure(model, state_l)
    pc_r, = capillary_pressure(model, state_r)

    ∇p = two_point_gradient(state_l.Pressure, state_r.Pressure, tpfa)

    @inline function phase_pot(phase)
        Δpc = two_point_capillary_gradient(pc_l, pc_r, tpfa.left, tpfa.right, phase, ref_index)
        ρ_avg = two_point_face_average_density(model, state_l, state_r, tpfa, phase)
        return -T_f*(∇p + Δpc + gΔz*ρ_avg)
    end
    return map(phase_pot, phases)
end

@inline function effective_transmissibility(state, face, kgrad)
    @inbounds T_f = state.Transmissibilities[face]
    if haskey(state, :PermeabilityMultiplier)
        K_mul = state.PermeabilityMultiplier
        get_kval(c) = @inbounds K_mul[c]
        m = face_average(get_kval, kgrad)
        T_f *= m
    end
    return T_f
end

@inline function effective_gravity_difference(state, face, kgrad)
    grav = state.TwoPointGravityDifference
    face_sign(::Any) = 1
    face_sign(x::TPFA) = x.face_sign
    @inbounds gΔz = face_sign(kgrad)*grav[face]
    return gΔz
end

@inline function darcy_permeability_potential_difference(
        face,
        state,
        model,
        flux_type,
        kgrad,
        upw,
        phase::Int
    )
    dpots = darcy_permeability_potential_differences(
        face,
        state,
        model,
        flux_type,
        kgrad,
        upw,
        (phase, )
    )
    return dpots[1]
end

@inline function face_average_density(model, state, tpfa, phase, ρ = state.PhaseMassDensities)
    return two_point_face_average_density(model, state, state, tpfa, phase, ρ, ρ)
end

"""
    two_point_face_average_density(model, state_l, state_r, tpfa, phase, ρ_l = state_l.PhaseMassDensities, ρ_r = state_r.PhaseMassDensities)

Density of `phase` used for the gravity term over a connection between cell
`tpfa.left` of `state_l` and cell `tpfa.right` of `state_r`.
"""
@inline function two_point_face_average_density(model, state_l, state_r, tpfa, phase, ρ_l = state_l.PhaseMassDensities, ρ_r = state_r.PhaseMassDensities)
    l, r = Jutul.cell_pair(tpfa)
    return 0.5*(@inbounds(ρ_r[phase, r]) + @inbounds(ρ_l[phase, l]))
end

@inline function two_point_face_average_density(model::Union{CompositionalModel, StandardBlackOilModel}, state_l, state_r, tpfa, phase, ρ_left = state_l.PhaseMassDensities, ρ_right = state_r.PhaseMassDensities)
    l = tpfa.left
    r = tpfa.right
    @inbounds ρ_l = ρ_left[phase, l]
    @inbounds ρ_r = ρ_right[phase, r]

    ϵ = MINIMUM_COMPOSITIONAL_SATURATION
    @inbounds s_l = state_l.Saturations[phase, l]
    @inbounds s_r = state_r.Saturations[phase, r]

    if s_l + s_r > ϵ
        ρ_avg =  (s_l*ρ_l + s_r*ρ_r)/(s_l + s_r)
    else
        ρ_avg = (ρ_r + ρ_l)/2
    end
    return ρ_avg
end

@inline function phase_face_average(phase_property, tpfa, phase)
    F(cell) = @inbounds phase_property[phase, cell]
    return face_average(F, tpfa)
end

pressure_gradient(state, disc) = gradient(state.Pressure, disc)

"""
    two_point_gradient(X_l, X_r, tpfa)

Difference `X_r[right] - X_l[left]` over a connection between two cells whose
values are stored in `X_l` and `X_r`. For an internal face both are the same.
"""
@inline function two_point_gradient(X_l::AbstractVector, X_r::AbstractVector, tpfa)
    l, r = Jutul.cell_pair(tpfa)
    return @inbounds X_r[r] - X_l[l]
end

"""
    two_point_upwind(upw, F, x_l, x_r, q)

Single-point upwinding over a connection between two cells: evaluates
`F(x_r, upw.right)` if `q` is negative and `F(x_l, upw.left)` otherwise, where
`x_l` and `x_r` hold the values of the left and right cell (for example the
arrays of a property in the left and right state). Only the upwind side is
evaluated.
"""
@inline function two_point_upwind(upw::SPU, F, x_l, x_r, q)
    if q < zero(q)
        x, cell = x_r, upw.right
    else
        x, cell = x_l, upw.left
    end
    return F(x, cell)
end

@inline function two_point_upwind(upw, F, x_l, x_r, q)
    # Other upwind discretizations (e.g. WENO) use a stencil of cells and are
    # only used on internal faces, where both sides are the same.
    G(cell) = F(x_l, cell)
    return upwind(upw, G, q)
end

"""
    two_point_cell_upwind(upw, X_l, X_r, q)

Single-point upwinding of the cell values `X_l` (left cell) and `X_r` (right
cell) over a connection between two cells, see [`two_point_upwind`](@ref).
"""
@inline function two_point_cell_upwind(upw, X_l::AbstractVector, X_r::AbstractVector, q)
    F(X, cell) = @inbounds X[cell]
    return two_point_upwind(upw, F, X_l, X_r, q)
end

@inline function two_point_cell_upwind(upw, X_l::AbstractVector{T}, X_r::AbstractVector{T}, q) where T<:Jutul.AdjointsDI.SparseConnectivityTracer.Dual
    # Type overload for adjoints - only pattern matters
    return X_l[upw.left] + X_r[upw.right]
end

"""
    two_point_phase_face_average(X_l, X_r, tpfa, phase)

Arithmetic average of a phase property over a connection between cell
`tpfa.left` of `X_l` and cell `tpfa.right` of `X_r`.
"""
@inline function two_point_phase_face_average(X_l, X_r, tpfa, phase)
    l, r = Jutul.cell_pair(tpfa)
    return 0.5*(@inbounds(X_r[phase, r]) + @inbounds(X_l[phase, l]))
end

@inline function phase_upwind(upw, m::AbstractMatrix, phase::Integer, q)
    F(cell) = @inbounds m[phase, cell]
    return upwind(upw, F, q)
end

@inline function phase_upwind(upw, m::AbstractMatrix{T}, phase::Integer, q) where T<:Jutul.AdjointsDI.SparseConnectivityTracer.Dual
    # Type overload for adjoints - only pattern matters
    return m[phase, upw.left] + m[phase, upw.right]
end

@inline function phase_upwind(upw, m_l::AbstractMatrix, m_r::AbstractMatrix, phase::Integer, q)
    F(m, cell) = @inbounds m[phase, cell]
    return two_point_upwind(upw, F, m_l, m_r, q)
end

@inline function phase_upwind(upw, m_l::AbstractMatrix{T}, m_r::AbstractMatrix{T}, phase::Integer, q) where T<:Jutul.AdjointsDI.SparseConnectivityTracer.Dual
    # Type overload for adjoints - only pattern matters
    return m_l[phase, upw.left] + m_r[phase, upw.right]
end

@inline function capillary_gradient(pc, tpfa::TPFA, ph, ph_ref)
    return capillary_gradient(pc, tpfa.left, tpfa.right, ph, ph_ref)
end

@inline function capillary_gradient(pc, c_l, c_r, ph, ph_ref)
    return two_point_capillary_gradient(pc, pc, c_l, c_r, ph, ph_ref)
end

"""
    two_point_capillary_gradient(pc_l, pc_r, c_l, c_r, ph, ph_ref)

Capillary pressure difference of phase `ph` relative to the reference phase over
a connection between cell `c_l` of `pc_l` and cell `c_r` of `pc_r`.
"""
@inline function two_point_capillary_gradient(::Nothing, ::Nothing, c_l, c_r, ph, ph_ref)
    return 0.0
end

@inline function two_point_capillary_gradient(pc_l, pc_r, c_l, c_r, ph, ph_ref)
    if ph == ph_ref
        Δp_c = zero(promote_type(eltype(pc_l), eltype(pc_r)))
    else
        pos = ph - (ph > ph_ref)
        Δp_c = @inbounds pc_r[pos, c_r] - pc_l[pos, c_l]
    end
    return Δp_c
end

"""
    component_mass_fluxes!(q, face, state, model, flux_type, kgrad, upw)

Implementation of component fluxes for a given system for a given face. Should
return a `StaticVector` with one entry per component.

$(SIGNATURES)

"""
function component_mass_fluxes!

end

"""
    update_total_masses!(totmass, tv, model, arg..., ix)

Update total masses for a given system. Number of input arguments varies based
on physical system under consideration.

$(SIGNATURES)

"""
function update_total_masses!

end
