using Jutul, JutulDarcy, Test
using JutulDarcy.Aquifers: CarterTracyAquifer, FetkovichAquifer, ConstantFluxAquifer
using JutulDarcy: Aquifers
using MultiComponentFlash
import ForwardDiff

@testset "Aquifer setup and validation" begin
    aquifer = setup_aquifer([1, 2]; type = :fetkovich,
        initial_pressure = 20e6, datum_depth = 1000.0,
        initial_water_volume = 1e8, compressibility = 1e-9,
        productivity_index = 1e-8, weights = [1, 3])
    @test aquifer.system isa FetkovichAquifer
    @test aquifer.weights == [0.25, 0.75]
    flux = setup_aquifer([1, 2]; type = :constant_flux, water_flux = 1e-5,
        weights = [2.0, 3.0])
    @test flux.weights == [2.0, 3.0]
    @test :setup_aquifer in names(JutulDarcy)
    @test all(name -> !(name in names(JutulDarcy)),
        (:Aquifers, :CarterTracyAquifer, :FetkovichAquifer, :ConstantFluxAquifer, :CumulativeWaterFlow))

    inputs = (initial_pressure = 1e7, datum_depth = 10.0, permeability = 1e-12,
        porosity = 0.2, compressibility = 1e-9, inner_radius = 10.0, thickness = 10.0)
    ct = setup_aquifer([1]; inputs...,
        influence_table = [0.0 1.0; 1.0 1.5; 2.0 1.75]).system
    @test ct.influence isa Jutul.LinearInterpolant
    for (time, pressure, slope) in ((-1.0, 0.5, 0.5), (0.5, 1.25, 0.5),
            (1.5, 1.625, 0.25), (3.0, 2.0, 0.25))
        @test ct.influence(time) ≈ pressure
        @test ForwardDiff.derivative(ct.influence, time) ≈ slope
    end
    # Parameter derivatives pass through both the interpolated pressure and
    # its slope in the Carter–Tracy equation.
    connection = Aquifers.AquiferCrossTerm([1], [1.0], [10.0], 0.0, 1, 1)
    reservoir = (Pressure = [9e6],)
    model = (system = ImmiscibleSystem((AqueousPhase(),)),)
    state0 = (CumulativeWaterFlow = [1.0],)
    function rate(permeability)
        state = merge(ct.parameters, (Permeability = permeability, AquiferTime = 5.0))
        state = map(x -> [x], state)
        return Aquifers.water_rate(ct, state, state0, reservoir, model, connection, 1, 5.0)
    end
    derivative = ForwardDiff.derivative(rate, 1e-12)
    finite_difference = (rate(1.0001e-12) - rate(0.9999e-12))/2e-16
    @test derivative ≈ finite_difference rtol = 1e-6
    for (key, value) in ((:porosity, 1.2), (:influence_angle, 361.0),
            (:permeability, -1.0), (:datum_depth, Inf), (:initial_pressure, NaN))
        bad_inputs = merge(inputs, NamedTuple{(key,)}((value,)))
        @test_throws ArgumentError CarterTracyAquifer(; bad_inputs...)
        try
            CarterTracyAquifer(; bad_inputs...)
        catch err
            message = sprint(showerror, err)
            @test occursin(string(key), message)
            @test occursin(string(value), message)
        end
    end
    for table in (zeros(1, 2), zeros(2, 3), [0.0 1.0; 0.0 2.0],
            [-1.0 1.0; 1.0 2.0], [0.0 NaN; 1.0 2.0])
        @test_throws ArgumentError CarterTracyAquifer(; inputs..., influence_table = table)
    end
    @test_throws ArgumentError setup_aquifer([1]; type = :unknown)
    @test_throws ArgumentError setup_aquifer(Int[]; type = :constant_flux, water_flux = 0.0)
    @test_throws ArgumentError setup_aquifer([0]; type = :constant_flux, water_flux = 0.0)
    @test_throws ArgumentError setup_aquifer([1]; type = :constant_flux, water_flux = Inf)
    @test_throws ArgumentError setup_aquifer([1]; type = :constant_flux, water_flux = 0.0, weights = [NaN])
end

@testset "Aquifer phase pressure and hydrostatic head" begin
    for reference in 1:3, water in 1:3
        phases = [LiquidPhase(), VaporPhase()]
        insert!(phases, water, AqueousPhase())
        system = ImmiscibleSystem(tuple(phases...); reference_phase_index = reference)
        model = (system = system,)
        state = Dict(:Pressure => [1e7, 2e7],
            :CapillaryPressure => [1e5 3e5; 2e5 5e5])
        row = water - (water > reference)
        correction = water == reference ? 0.0 : state[:CapillaryPressure][row, 1]
        @test JutulDarcy.phase_pressure(model, state, water, 1) ≈ 1e7 + correction
        gradient = JutulDarcy.capillary_gradient(state[:CapillaryPressure], 1, 2, water, reference)
        @test gradient ≈ JutulDarcy.phase_pressure(model, state, water, 2) -
            JutulDarcy.phase_pressure(model, state, water, 1) - 1e7
        ct = Aquifers.AquiferCrossTerm([1], [1.0], [100.0], 10.0, water, water)
        aquifer = (InitialPressure = [11e6], DatumDepth = [50.0], WaterDensity = [1000.0])
        @test Aquifers.aquifer_drawdown(aquifer, state, model, ct, 1) ≈ 1.5e6 - correction
        delete!(state, :CapillaryPressure)
        @test JutulDarcy.phase_pressure(model, state, water, 1) == 1e7
    end
end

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

@testset "Compositional aquifer water balance" begin
    grid = CartesianMesh((1, 1, 1), (10.0, 10.0, 10.0))
    domain = reservoir_domain(grid; porosity = 0.2, permeability = 1e-12)
    # Exercise both water component positions and the separate aqueous phase.
    for water_first in (true, false), separate_water in (true, false)
        names = water_first ? ["Water", "CarbonDioxide"] : ["CarbonDioxide", "Water"]
        mixture = MultiComponentMixture(names)
        water = water_first ? 1 : 2
        mixture.component_names[water] = water_first ? "H2O" : "Water"
        k = water_first ? [0.01, 10.0] : [10.0, 0.01]
        eos = KValuesEOS(k, mixture)
        phases = separate_water ? (AqueousPhase(), LiquidPhase(), VaporPhase()) :
            (LiquidPhase(), VaporPhase())
        densities = separate_water ? [1000.0, 800.0, 100.0] : [1000.0, 100.0]
        # The separate phase is the final component, even when the EOS also
        # contains water. Use a dry EOS for this variant.
        if separate_water
            eos = GenericCubicEOS(MultiComponentMixture(["n-Decane", "Methane"]))
            water = 3
        end
        system = MultiPhaseCompositionalSystemLV(eos, phases; reference_densities = densities)
        aquifer = setup_aquifer([1]; type = :constant_flux, water_flux = 1e-4)
        model = setup_reservoir_model(domain, system; aquifers = aquifer,
            backend = :csc, block_backend = false, extra_outputs = [:TotalMasses])
        reservoir = model[:Reservoir]
        @test Aquifers.water_component(system) == water
        @test Aquifers.water_phase(system) == 1
        set_secondary_variables!(reservoir;
            PhaseMassDensities = ConstantCompressibilityDensities(system, 1e7, densities,
                fill(1e-8, length(phases))))
        if !separate_water
            set_secondary_variables!(reservoir; Saturations = JutulDarcy.SaturationsFromDensities())
        end
        z = water_first ? [0.8, 0.2] : [0.2, 0.8]
        saturation = separate_water ? (ImmiscibleSaturation = 0.5,) : NamedTuple()
        state0 = setup_reservoir_state(model; Pressure = 1e7,
            OverallMoleFractions = z, saturation...)
        @test state0[:Aquifer][:CumulativeWaterFlow] == [0.0]
        parameters = setup_parameters(model)
        initial = Jutul.evaluate_all_secondary_variables(reservoir, state0[:Reservoir], parameters[:Reservoir])
        sim = Simulator(model; state0, parameters)
        config = simulator_config(sim; info_level = -1, error_on_incomplete = true)
        config[:linear_solver] = nothing
        JutulDarcy.set_default_cnv_mb!(config, model; tol_cnv = 1e-12, tol_mb = 1e-12)
        forces = [setup_reservoir_forces(model),
            setup_reservoir_forces(model; Aquifer = (water_flux = -1e-4,))]
        states, _ = simulate(sim, [10.0, 10.0]; forces, config)
        for (i, state) in enumerate(states)
            volume = i == 1 ? 1e-3 : 0.0
            @test only(state[:Aquifer][:CumulativeWaterFlow]) ≈ volume atol = 1e-10
            added = state[:Reservoir][:TotalMasses] - initial[:TotalMasses]
            expected = zeros(size(added))
            expected[water, 1] = densities[1]*volume
            @test added ≈ expected atol = 1e-5
        end
    end
    dry = MultiPhaseCompositionalSystemLV(
        KValuesEOS([0.01, 10.0], MultiComponentMixture(["n-Decane", "Methane"])))
    @test_throws ArgumentError setup_reservoir_model(domain, dry;
        aquifers = setup_aquifer([1]; type = :constant_flux, water_flux = 0.0))
end

@testset "Aquifer solver groups and default state" begin
    grid = CartesianMesh((2, 1, 1), (200.0, 100.0, 10.0))
    domain = reservoir_domain(grid; porosity = 0.2, permeability = 1e-12)
    system = ImmiscibleSystem((AqueousPhase(), LiquidPhase());
        reference_densities = [1000.0, 800.0])
    well = setup_vertical_well(domain, 1, 1; name = :Producer)
    aquifer = setup_aquifer([2]; type = :constant_flux, water_flux = 1e-5)
    for wells in ([], [well]), split_wells in (false, true), together in (false, true)
        model = setup_reservoir_model(domain, system; aquifers = aquifer, wells,
            split_wells, assemble_wells_together = together)
        keys = collect(Base.keys(model.models))
        group(key) = model.groups[findfirst(isequal(key), keys)]
        @test group(:Aquifer) != group(:Reservoir)
        if !isempty(wells)
            facility = split_wells == false ? :Facility : :Producer_ctrl
            @test group(:Aquifer) == group(facility)
        end
        state = setup_reservoir_state(model; Pressure = 1e7, Saturations = [0.5, 0.5])
        @test state[:Aquifer][:CumulativeWaterFlow] == [0.0]
        @test setup_state(model[:Aquifer])[:CumulativeWaterFlow] == [0.0]
    end
end

@testset "Numerical aquifer initialization" begin
    aquifers = Dict(1 => (aquifer_cells = [(cell = 2, pressure = 2e7)],))
    system = ImmiscibleSystem((AqueousPhase(), LiquidPhase()))
    init = Dict(:Pressure => [1e7, 1e7], :Saturations => [0.2 0.2; 0.8 0.8])
    Aquifers.initialize_numerical_aquifers!(init, (system = system,), aquifers)
    @test init[:Saturations][:, 2] == [1.0, 0.0]
    @test init[:Saturations][:, 1] == [0.2, 0.8]
    @test init[:Pressure] == [1e7, 2e7]
    mixture = MultiComponentMixture(["Water", "CarbonDioxide"])
    system = MultiPhaseCompositionalSystemLV(KValuesEOS([0.01, 10.0], mixture))
    init = Dict(:Pressure => [1e7, 1e7], :OverallMoleFractions => [0.2 0.2; 0.8 0.8])
    Aquifers.initialize_numerical_aquifers!(init, (system = system,), aquifers)
    @test init[:OverallMoleFractions][:, 2] == [1.0, 0.0]

    # All cells in a numerical aquifer must bypass MULTPV and NTG scaling.
    cells = [(cell = c, satnum = 2, pvtnum = 3, permeability = 2e-12,
        porosity = 0.3, area = 10.0, length = 20.0, depth = 1000.0) for c in 2:3]
    aquifers = Dict(1 => (aquifer_cells = cells,))
    multipliers = [0.5, 0.5, 0.5]
    Aquifers.set_numerical_aquifer_multipliers!(multipliers, aquifers)
    @test multipliers == [0.5, 1.0, 1.0]
    perm, poro = fill(1e-12, 3, 3), fill(0.2, 3)
    satnum, pvtnum = ones(Int, 3), ones(Int, 3)
    extra = Dict(:net_to_gross => fill(0.5, 3))
    Aquifers.set_numerical_aquifer_properties!(perm, poro, satnum, pvtnum, extra, aquifers)
    @test perm[:, 2:3] == fill(2e-12, 3, 2)
    @test poro == [0.2, 0.3, 0.3]
    @test satnum == [1, 2, 2]
    @test pvtnum == [1, 3, 3]
    @test extra[:net_to_gross] == [0.5, 1.0, 1.0]

    mesh = CartesianMesh((3, 1, 1), (30.0, 10.0, 10.0))
    domain = reservoir_domain(mesh; porosity = 0.2, permeability = 1e-12)
    Aquifers.set_numerical_aquifer_geometry!(domain, aquifers)
    @test domain[:volumes][2:3] == [200.0, 200.0]
    @test domain[:cell_centroids][3, 2:3] == [1000.0, 1000.0]
    @test domain[:numerical_aquifers] === aquifers
    set_mesh_entity_tag!(mesh, BoundaryFaces(), :orientation, :vertical, [1])
    set_mesh_entity_tag!(mesh, BoundaryFaces(), :ijk_orientation, :i, [1])
    set_mesh_entity_tag!(mesh, BoundaryFaces(), :ijk_orientation, :j, Int[])
    set_mesh_entity_tag!(mesh, BoundaryFaces(), :ijk_orientation, :k, Int[])
    connected = Dict(1 => (aquifer_cells = cells, boundary_faces = [1],
        added_faces = [1], trans_option = [0], boundary_transmult = [2.0],
        aquifer_faces = [2]))
    T, count = Aquifers.set_aquifer_transmissibilities!(zeros(2), mesh, perm,
        fill(0.5, 3), connected, [zeros(3) for _ in 1:3],
        [[5.0, 0.0, 0.0]], [1], [20.0])
    @test count == 2
    @test T ≈ [2e-12, 1e-12]
end

@testset "Aquifer deck setup and scheduled flux" begin
    mktempdir() do dir
        path = joinpath(dir, "AQUIFERS.DATA")
        write(path, """
        RUNSPEC
        METRIC
        DIMENS
        2 1 1 /
        WATER
        GRID
        DXV
        2*100 /
        DYV
        100 /
        DZV
        10 /
        TOPS
        2*1000 /
        PORO
        2*0.2 /
        PERMX
        2*1000 /
        COPY
        PERMX PERMY /
        PERMX PERMZ /
        /
        AQUANCON
        1 1 1 1 1 1 1 'I-' /
        2 2 2 1 1 1 1 'I+' /
        3 1 2 1 1 1 1 'K-' /
        /
        PROPS
        PVTW
        100 1 1e-5 1 0 /
        DENSITY
        800 1000 100 /
        ROCK
        100 1e-6 /
        SOLUTION
        PRESSURE
        2*100 /
        AQUCT
        1 1005 1* 1000 0.2 1e-5 10 10 360 /
        /
        AQUFETP
        2 1005 120 1e6 1e-5 1 /
        /
        AQUFLUX
        3 1e-5 /
        /
        SCHEDULE
        TSTEP
        1e-4 /
        AQUFLUX
        3 -1e-5 /
        /
        TSTEP
        1e-4 /
        END
        """)
        case, data = setup_case_from_data_file(path; include_data = true,
            parse_arg = (silent = true,), backend = :csc, block_backend = false)
        @test case.model[:Aquifer1].system isa CarterTracyAquifer
        @test case.model[:Aquifer2].system isa FetkovichAquifer
        @test case.model[:Aquifer3].system isa ConstantFluxAquifer
        @test only(case.parameters[:Aquifer1][:InitialPressure]) ≈ 1e7
        @test case.forces[2][:Aquifer3].water_flux < 0
        sim = Simulator(case.model; state0 = case.state0, parameters = case.parameters)
        config = simulator_config(sim; info_level = -1, error_on_incomplete = true)
        config[:linear_solver] = nothing
        states, _ = simulate(sim, case.dt; forces = case.forces, config)
        @test length(states) == 2
        @test only(states[1][:Aquifer3][:CumulativeWaterFlow]) > 0
        @test only(states[2][:Aquifer3][:CumulativeWaterFlow]) ≈ 0.0 atol = 1e-10

        # The legacy constant-pressure path shares the moved face lookup.
        data["SOLUTION"]["AQUCHWAT"] = [Any[1, 1005.0, "PRES", 12e6,
            1e-10, 1.0, 1.0, -Inf, Inf, "NO", "NO", "NO", "NO", 1.0, 300.0]]
        bc, _ = Aquifers.parse_aquifer_bc(case.model, data, case.model[:Reservoir].system)
        @test length(bc) == 1
        @test only(bc).cell == 1
    end
end
