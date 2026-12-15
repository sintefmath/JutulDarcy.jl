using Jutul, JutulDarcy, Test

@testset "Analytical aquifer cross terms" begin
    p0 = 10e6
    rho = 1000.0
    permeability = 1e-12
    grid = CartesianMesh((2, 1, 1), (200.0, 100.0, 10.0))
    domain = reservoir_domain(grid; porosity = 0.2, permeability)
    system = ImmiscibleSystem((AqueousPhase(),); reference_densities = [rho])
    ct = CarterTracyAquifer(; initial_pressure = p0 + 1e6, datum_depth = 5.0,
        permeability, porosity = 0.2, compressibility = 1e-9, inner_radius = 10.0,
        thickness = 10.0, influence_table = [0.0 1.0; 1.0 1.5; 2.0 1.75])
    fet = FetkovichAquifer(; initial_pressure = p0 + 2e6, datum_depth = 5.0,
        initial_water_volume = 1e5, compressibility = 1e-8, productivity_index = 1e-10)
    flux = ConstantFluxAquifer(; water_flux = 2e-5)
    aquifers = [
        setup_aquifer(ct, [1, 2]; name = :CarterTracy, weights = [1, 3], gravity = 0),
        setup_aquifer(fet, [2]; name = :Fetkovich, gravity = 0),
        setup_aquifer(flux, [1, 2]; name = :Flux, weights = [2.0, 3.0])
    ]
    model = setup_reservoir_model(domain, system;
        aquifers, backend = :csc, block_backend = false, extra_outputs = [:TotalMasses])
    set_secondary_variables!(model[:Reservoir];
        PhaseMassDensities = ConstantCompressibilityDensities(system, p0, [rho], [1e-8]))
    parameters = setup_parameters(model)
    @test parameters[:CarterTracy][:Permeability] == [permeability]
    @test parameters[:Fetkovich][:ProductivityIndex] == [1e-10]
    @test parameters[:Flux][:WaterFlux] == [2e-5]
    state0 = setup_reservoir_state(model; Pressure = [p0, p0])
    dt = [10.0, 25.0]
    forces = [
        setup_reservoir_forces(model),
        setup_reservoir_forces(model; Flux = (water_flux = -4e-5,))
    ]
    sim = Simulator(model; state0, parameters)
    config = simulator_config(sim; info_level = -1, error_on_incomplete = true)
    config[:linear_solver] = nothing
    states, _ = simulate(sim, dt; forces, config)
    @test length(states) == 2

    volume(state, key) = only(state[key][:CumulativeWaterFlow])
    ct0, fet0, flux0 = 0.0, 0.0, 0.0
    t = 0.0
    for (state, step, slope, intercept, flux_rate) in zip(
            states, dt, [0.5, 0.25], [1.0, 1.25], [1e-4, -2e-4]
        )
        p1, p2 = state[:Reservoir][:Pressure]
        tc = 20.0
        beta = 2π*0.2*1e-9*100*10
        influence = intercept + slope*(t + step)/tc
        drawdown = p0 + 1e6 - (0.25*p1 + 0.75*p2)
        ct_rate = (beta*drawdown - ct0*slope)/(tc*(influence - slope*t/tc))
        @test volume(state, :CarterTracy) ≈ ct0 + step*ct_rate

        capacity = 1e5*1e-8
        rate_factor = -expm1(-step*1e-10/capacity)*capacity/step
        fet_rate = rate_factor*(p0 + 2e6 - p2 - fet0/capacity)
        @test volume(state, :Fetkovich) ≈ fet0 + step*fet_rate
        @test volume(state, :Flux) ≈ flux0 + step*flux_rate

        ct0 = volume(state, :CarterTracy)
        fet0 = volume(state, :Fetkovich)
        flux0 = volume(state, :Flux)
        initial_pore_volume = 0.2*200*100*10
        reservoir_influx = sum(state[:Reservoir][:TotalMasses])/rho - initial_pore_volume
        @test reservoir_influx ≈ ct0 + fet0 + flux0
        t += step
    end
end
