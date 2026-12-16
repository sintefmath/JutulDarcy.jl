function water_phase(system)
    ix = findfirst(isequal(AqueousPhase()), get_phases(system))
    isnothing(ix) && throw(ArgumentError("An analytical aquifer requires an aqueous reservoir phase."))
    return ix
end

function water_phase(system::CompositionalSystem)
    phase = findfirst(isequal(AqueousPhase()), get_phases(system))
    if isnothing(phase)
        # In two-phase compositional models, water belongs to the liquid
        # mixture instead of a separate immiscible aqueous phase.
        water_component(system)
        phase = findfirst(isequal(LiquidPhase()), get_phases(system))
    end
    isnothing(phase) && throw(ArgumentError("An analytical aquifer requires a water-bearing reservoir phase."))
    return phase
end

function find_water_component(system::CompositionalSystem)
    names = component_names(system)
    if has_other_phase(system) && AqueousPhase() in get_phases(system)
        return length(names)
    end
    return findfirst(name -> lowercase(name) in ("h2o", "water"), names)
end

water_component(system) = water_phase(system)

function water_component(system::CompositionalSystem)
    component = find_water_component(system)
    isnothing(component) && throw(ArgumentError("An analytical aquifer requires a water component, got $(component_names(system))."))
    return component
end

function add_aquifer_cross_terms!(model, label, aquifer, reservoir)
    haskey(reservoir.equations, :energy_conservation) &&
        throw(ArgumentError("Analytical aquifers currently require an isothermal reservoir."))
    cells = aquifer.cells
    data = reservoir.data_domain
    all(c -> c <= number_of_cells(data), cells) ||
        throw(ArgumentError("Aquifer $label contains a cell index outside the reservoir."))
    centroids = data[:cell_centroids]
    if size(centroids, 1) == 3
        depths = centroids[3, cells]
    else
        depths = zeros(length(cells))
    end
    phase = water_phase(reservoir.system)
    component = water_component(reservoir.system)
    ct = AquiferCrossTerm(cells, aquifer.weights, depths, aquifer.gravity, phase, component)
    Jutul.add_cross_term!(model, ct; target = :Reservoir, source = label, equation = :mass_conservation)
    Jutul.add_cross_term!(model, ct; target = label, source = :Reservoir, equation = :water_balance)
    return model
end

Jutul.cross_term_entities(ct::AquiferCrossTerm, ::ConservationLaw, model) = ct.cells
Jutul.cross_term_entities(ct::AquiferCrossTerm, ::AquiferWaterBalance, model) = fill(1, length(ct.cells))

function Jutul.update_cross_term_in_entity!(out, i, reservoir, reservoir0, state, state0,
        model_r, model_a, ct::AquiferCrossTerm, ::ConservationLaw, dt, ldisc = nothing
    )
    rate = water_rate(model_a.system, state, state0, reservoir, model_r, ct, i, dt)
    density = reference_densities(model_r.system)[ct.water_phase]
    out .= 0
    # Keep a target entry for residual assembly even for prescribed rates.
    out[ct.water_component] = -density*rate + 0*reservoir[:Pressure][ct.cells[i]]
end

function Jutul.update_cross_term_in_entity!(out, i, state, state0, reservoir, reservoir0,
        model_a, model_r, ct::AquiferCrossTerm, ::AquiferWaterBalance, dt, ldisc = nothing
    )
    rate = water_rate(model_a.system, state, state0, reservoir, model_r, ct, i, dt)
    # The rate can depend on the previous cumulative flow alone. The current
    # variable supplies the target entry without changing the Jacobian.
    out[] = dt*rate + 0*only(state.CumulativeWaterFlow)
end

function aquifer_drawdown(state, reservoir, model, ct, i)
    initial_pressure = only(state.InitialPressure)
    water_density = only(state.WaterDensity)
    datum_depth = only(state.DatumDepth)
    depth_difference = ct.depths[i] - datum_depth
    hydrostatic_head = water_density*ct.gravity*depth_difference
    aquifer_pressure = initial_pressure + hydrostatic_head
    reservoir_pressure = phase_pressure(model, reservoir, ct.water_phase, ct.cells[i])
    return aquifer_pressure - reservoir_pressure
end

function water_rate(::FetkovichAquifer, state, state0, reservoir, model, ct, i, dt)
    capacity = only(state.InitialWaterVolume)*only(state.Compressibility)
    productivity = only(state.ProductivityIndex)
    elapsed = dt*productivity/capacity
    depletion = only(state0.CumulativeWaterFlow)/capacity
    drawdown = aquifer_drawdown(state, reservoir, model, ct, i) - depletion
    # Integrate aquifer pressure decline over the step with end-of-step
    # reservoir pressure. expm1 retains precision for small time steps.
    factor = -expm1(-elapsed)/elapsed
    return ct.weights[i]*productivity*factor*drawdown
end

function water_rate(aquifer::CarterTracyAquifer, state, state0, reservoir, model, ct, i, dt)
    porosity = only(state.Porosity)
    compressibility = only(state.Compressibility)
    radius = only(state.InnerRadius)
    viscosity = only(state.WaterViscosity)
    permeability = only(state.Permeability)
    thickness = only(state.Thickness)
    angle_fraction = only(state.InfluenceAngle)/360
    storage = porosity*compressibility*radius^2
    time_constant = storage*viscosity/permeability
    influx_constant = 2π*storage*thickness*angle_fraction
    elapsed = only(state.AquiferTime)
    td = elapsed/time_constant
    td_end = (elapsed + dt)/time_constant
    influence = aquifer.influence(td_end)
    slope = ForwardDiff.derivative(aquifer.influence, td_end)
    drawdown = aquifer_drawdown(state, reservoir, model, ct, i)
    previous = only(state0.CumulativeWaterFlow)
    pressure_response = influx_constant*drawdown
    history_response = previous*slope
    response_time = time_constant*(influence - td*slope)
    return ct.weights[i]*(pressure_response - history_response)/response_time
end

function water_rate(::ConstantFluxAquifer, state, state0, reservoir, model, ct, i, dt)
    flux = only(state.ScheduledWaterFlux)
    if isnan(flux)
        flux = only(state.WaterFlux)
    end
    return ct.weights[i]*flux
end
