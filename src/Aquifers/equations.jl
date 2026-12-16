Jutul.default_value(model, ::CumulativeWaterFlow) = 0.0
Jutul.need_default_primary(model, ::CumulativeWaterFlow) = false
Jutul.number_of_equations_per_entity(::SimulationModel, ::AquiferWaterBalance) = 1
Jutul.local_discretization(::AquiferWaterBalance, i) = nothing

function Jutul.select_primary_variables!(vars, ::AbstractAnalyticalAquifer, model)
    vars[:CumulativeWaterFlow] = CumulativeWaterFlow()
end

function Jutul.select_equations!(eqs, ::AbstractAnalyticalAquifer, model)
    eqs[:water_balance] = AquiferWaterBalance()
end

function Jutul.update_equation_in_entity!(out, i, state, state0, ::AquiferWaterBalance,
        model, dt, ldisc = nothing
    )
    out[] = state0.CumulativeWaterFlow[i] - state.CumulativeWaterFlow[i]
end

function Jutul.initialize_extra_state_fields!(state, ::CarterTracyAquifer, model; kwarg...)
    state[:AquiferTime] = [0.0]
end

function Jutul.update_before_step!(storage, ::CarterTracyAquifer, model, dt, forces;
        time = 0.0, kwarg...
    )
    storage.state.AquiferTime[1] = time
end

function Jutul.initialize_extra_state_fields!(state, ::ConstantFluxAquifer, model; kwarg...)
    state[:ScheduledWaterFlux] = [NaN]
end

function Jutul.update_before_step!(storage, ::ConstantFluxAquifer, model, dt, forces; kwarg...)
    flux = NaN
    if !isnothing(forces)
        flux = get(forces, :water_flux, flux)
    end
    storage.state.ScheduledWaterFlux[1] = flux
end
