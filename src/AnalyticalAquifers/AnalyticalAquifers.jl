module AnalyticalAquifers

using Jutul
import ..JutulDarcy
import ..JutulDarcy: AqueousPhase, CompositionalSystem, get_phases, number_of_components,
    reference_densities, gravity_constant, capillary_pressure

export AbstractAnalyticalAquifer, CarterTracyAquifer, FetkovichAquifer,
    ConstantFluxAquifer, CumulativeWaterFlow, setup_aquifer

abstract type AbstractAnalyticalAquifer <: JutulSystem end
abstract type PressureDrivenAquifer <: AbstractAnalyticalAquifer end

# van Everdingen–Hurst infinite radial aquifer, constant terminal rate.
const DEFAULT_INFLUENCE_TIMES = [
    0.01, 0.05, 0.1, 0.15, 0.2, 0.25, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 1.0,
    1.5, 2, 2.5, 3, 4, 5, 6, 7, 8, 9, 10, 15, 20, 25, 30, 40, 50, 60, 70, 80,
    90, 100, 150, 200, 250, 300, 400, 500, 600, 700, 800, 900, 1000, 2000, 5000, 8000, 10000
]
const DEFAULT_INFLUENCE_PRESSURES = [
    0.112, 0.229, 0.315, 0.376, 0.424, 0.469, 0.503, 0.564, 0.616, 0.659, 0.702,
    0.735, 0.772, 0.802, 0.927, 1.020, 1.101, 1.169, 1.275, 1.362, 1.436, 1.500,
    1.556, 1.604, 1.651, 1.829, 1.960, 2.067, 2.147, 2.282, 2.388, 2.476, 2.550,
    2.615, 2.672, 2.723, 2.921, 3.064, 3.173, 3.263, 3.406, 3.516, 3.608, 3.684,
    3.750, 3.809, 3.860, 4.1801, 4.6350, 4.8732, 4.9815
]

"""
    CarterTracyAquifer(; initial_pressure, datum_depth, permeability, porosity,
        compressibility, inner_radius, thickness, influence_angle = 360,
        water_density = 1000, water_viscosity = 1e-3, influence_table = nothing)

Carter–Tracy aquifer with SI inputs and an influence angle in degrees. Supply
an optional two-column matrix of dimensionless time and pressure to replace
the infinite radial influence table.
"""
struct CarterTracyAquifer{P, T, V} <: PressureDrivenAquifer
    parameters::P
    influence_times::T
    influence_pressures::V
end

function CarterTracyAquifer(;
        initial_pressure, datum_depth, permeability, porosity, compressibility,
        inner_radius, thickness, influence_angle = 360.0, water_density = 1000.0,
        water_viscosity = 1e-3, influence_table = nothing
    )
    if isnothing(influence_table)
        times = DEFAULT_INFLUENCE_TIMES
        pressures = DEFAULT_INFLUENCE_PRESSURES
    else
        size(influence_table, 2) == 2 ||
            throw(ArgumentError("The influence table must have two columns."))
        times = influence_table[:, 1]
        pressures = influence_table[:, 2]
        length(times) >= 2 && all(isfinite, times) && first(times) >= 0 &&
            all(>(0), diff(times)) && all(isfinite, pressures) ||
            throw(ArgumentError("Influence tables require finite values and at least two strictly increasing nonnegative times."))
    end
    check_positive(; permeability, porosity, compressibility, inner_radius,
        thickness, influence_angle, water_density, water_viscosity)
    porosity <= 1 && influence_angle <= 360 ||
        throw(ArgumentError("Porosity must be at most 1 and influence angle at most 360 degrees."))
    check_datum(initial_pressure, datum_depth)
    parameters = (
        InitialPressure = initial_pressure, DatumDepth = datum_depth,
        WaterDensity = water_density, WaterViscosity = water_viscosity,
        Permeability = permeability, Porosity = porosity, Compressibility = compressibility,
        InnerRadius = inner_radius, Thickness = thickness, InfluenceAngle = influence_angle
    )
    return CarterTracyAquifer(parameters, times, pressures)
end

"""
    FetkovichAquifer(; initial_pressure, datum_depth, initial_water_volume,
        compressibility, productivity_index, water_density = 1000)

Fetkovich aquifer with SI inputs. Water volume and productivity index use
surface water volume, with productivity index in m³/(Pa s).
"""
struct FetkovichAquifer{P} <: PressureDrivenAquifer
    parameters::P
end

function FetkovichAquifer(;
        initial_pressure, datum_depth, initial_water_volume, compressibility,
        productivity_index, water_density = 1000.0
    )
    check_positive(; initial_water_volume, compressibility, productivity_index, water_density)
    check_datum(initial_pressure, datum_depth)
    return FetkovichAquifer((
        InitialPressure = initial_pressure, DatumDepth = datum_depth, WaterDensity = water_density,
        InitialWaterVolume = initial_water_volume, Compressibility = compressibility,
        ProductivityIndex = productivity_index
    ))
end

"""
    ConstantFluxAquifer(; water_flux)

Aquifer with a prescribed signed water flux in surface m³/(m² s). Positive
flux adds water to the reservoir.
"""
struct ConstantFluxAquifer{P} <: AbstractAnalyticalAquifer
    parameters::P
end

function ConstantFluxAquifer(; water_flux)
    isfinite(water_flux) || throw(ArgumentError("Aquifer water flux must be finite."))
    return ConstantFluxAquifer((WaterFlux = water_flux,))
end

function check_positive(; kwarg...)
    for (name, val) in pairs(kwarg)
        isfinite(val) && val > 0 || throw(ArgumentError("Aquifer $name must be finite and positive."))
    end
end

function check_datum(initial_pressure, datum_depth)
    check_positive(; initial_pressure)
    isfinite(datum_depth) || throw(ArgumentError("Aquifer datum depth must be finite."))
end

struct AquiferDomain{A, I, W, G} <: JutulDomain
    name::Symbol
    system::A
    cells::I
    weights::W
    gravity::G
end

"""
    setup_aquifer(aquifer, cells; name = :Aquifer, weights = ones(length(cells)),
        gravity = gravity_constant)

Connect an analytical aquifer to active reservoir cell indices. For
pressure-driven aquifers, the weights are relative connection strengths.
For a constant-flux aquifer, supply the effective connection areas in m².
Pass the connection to `setup_reservoir_model` with the `aquifers` keyword.
"""
function setup_aquifer(aquifer::AbstractAnalyticalAquifer, cells;
        name::Symbol = :Aquifer, weights = ones(length(cells)), gravity = gravity_constant
    )
    length(cells) == length(weights) && !isempty(cells) ||
        throw(ArgumentError("Aquifer $name must have a weight for every connected cell."))
    all(>(0), cells) || throw(ArgumentError("Aquifer cell indices must be positive."))
    all(w -> isfinite(w) && w >= 0, weights) && any(>(0), weights) ||
        throw(ArgumentError("Aquifer connection weights must be finite, nonnegative and positive in at least one cell."))
    isfinite(gravity) || throw(ArgumentError("Aquifer gravity must be finite."))
    weights = collect(weights)
    if aquifer isa PressureDrivenAquifer
        weights = weights ./ sum(weights)
    end
    return AquiferDomain(name, aquifer, collect(Int, cells), weights, gravity)
end

"""
Signed cumulative surface water volume transferred to the reservoir in m³.
"""
struct CumulativeWaterFlow <: ScalarVariable end
struct AquiferWaterBalance <: JutulEquation end
struct AquiferParameter <: ScalarVariable end

Jutul.default_value(model, ::CumulativeWaterFlow) = 0.0
Jutul.number_of_equations_per_entity(::SimulationModel, ::AquiferWaterBalance) = 1
Jutul.local_discretization(::AquiferWaterBalance, i) = nothing

function Jutul.select_primary_variables!(vars, ::AbstractAnalyticalAquifer, model)
    vars[:CumulativeWaterFlow] = CumulativeWaterFlow()
end

function Jutul.select_equations!(eqs, ::AbstractAnalyticalAquifer, model)
    eqs[:water_balance] = AquiferWaterBalance()
end

function Jutul.select_parameters!(parameters, aquifer::AbstractAnalyticalAquifer, model)
    for key in keys(aquifer.parameters)
        parameters[key] = AquiferParameter()
    end
end

function Jutul.default_parameter_values(data, model, ::AquiferParameter, key)
    return data[key]
end

function aquifer_model(aquifer::AquiferDomain, context)
    parameters = DataDomain(aquifer)
    for (key, val) in pairs(aquifer.system.parameters)
        parameters[key] = [val]
    end
    return SimulationModel(aquifer, aquifer.system; context, data_domain = parameters)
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

struct AquiferCrossTerm{C, W, D, R} <: Jutul.AdditiveCrossTerm
    cells::C
    weights::W
    depths::D
    gravity::R
    water_phase::Int
    water_component::Int
end

function water_phase(system)
    ix = findfirst(isequal(AqueousPhase()), get_phases(system))
    isnothing(ix) && throw(ArgumentError("An analytical aquifer requires an aqueous reservoir phase."))
    return ix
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
    component = phase
    if reservoir.system isa CompositionalSystem
        component = number_of_components(reservoir.system)
    end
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

function water_pressure(state, model, phase, cell)
    pressure = state[:Pressure][cell]
    pc, ref = capillary_pressure(model, state)
    if !isnothing(pc) && phase != ref
        row = phase
        if phase > ref
            row -= 1
        end
        pressure += pc[row, cell]
    end
    return pressure
end

function aquifer_drawdown(state, reservoir, model, ct, i)
    head = only(state.InitialPressure) + only(state.WaterDensity)*ct.gravity*(ct.depths[i] - only(state.DatumDepth))
    return head - water_pressure(reservoir, model, ct.water_phase, ct.cells[i])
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
    storage = only(state.Porosity)*only(state.Compressibility)*only(state.InnerRadius)^2
    time_constant = storage*only(state.WaterViscosity)/only(state.Permeability)
    influx_constant = 2π*storage*only(state.Thickness)*only(state.InfluenceAngle)/360
    elapsed = only(state.AquiferTime)
    td = elapsed/time_constant
    td_end = (elapsed + dt)/time_constant
    times, pressures = aquifer.influence_times, aquifer.influence_pressures
    j = clamp(searchsortedlast(times, Jutul.value(td_end)), 1, length(times) - 1)
    slope = (pressures[j+1] - pressures[j])/(times[j+1] - times[j])
    influence = pressures[j] + (td_end - times[j])*slope
    drawdown = aquifer_drawdown(state, reservoir, model, ct, i)
    previous = only(state0.CumulativeWaterFlow)
    return ct.weights[i]*(influx_constant*drawdown - previous*slope)/(time_constant*(influence - td*slope))
end

function water_rate(::ConstantFluxAquifer, state, state0, reservoir, model, ct, i, dt)
    flux = only(state.ScheduledWaterFlux)
    if isnan(flux)
        flux = only(state.WaterFlux)
    end
    return ct.weights[i]*flux
end

include("deck.jl")

end
