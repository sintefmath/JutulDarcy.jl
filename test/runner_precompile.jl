using Test, JutulDarcy, Jutul
using JutulDarcy: PrecompileWorkloads

@testset "Project simulation mode" begin
    @test :set_default_mode ∉ names(JutulDarcy)
    @test_throws ArgumentError JutulDarcy.set_default_mode(:both)
    case = JutulDarcy.setup_mini_wellcase(:immiscible_2ph; nstep = 1)
    function context(; kwarg...)
        sim, _ = setup_reservoir_simulator(case; info_level = -1, kwarg...)
        return JutulDarcy.reservoir_model(sim.model).context
    end
    mktempdir() do dir
        previous = Base.active_project(false)
        project = joinpath(dir, "Project.toml")
        cp(Base.active_project(), project)
        try
            Base.set_active_project(project)
            JutulDarcy.set_default_mode(:ka)
            @test context() isa Jutul.KernelAbstractionsContext
            @test context(mode = :default) isa Jutul.ParallelCSRContext
            JutulDarcy.set_default_mode(:default)
            @test context() isa Jutul.ParallelCSRContext
        finally
            Base.set_active_project(previous)
        end
    end
end

@testset "Precompile selections" begin
    app = PrecompileWorkloads
    @test !isdefined(JutulDarcy, :JutulDarcyRun)
    @test_throws TypeError set_precompile(gui = :on)
    @test_throws ArgumentError set_precompile(models = [:unknown])
    @test_throws ArgumentError set_precompile(eos = :unsupported)
    @test_throws ArgumentError set_precompile(files = [(@__FILE__) * ".missing"])
    small = app.precompile_plan()
    for invalid in (4, [0], [2, -1], [true], [2.5], "1:3")
        @test_throws ArgumentError set_precompile(components = invalid)
    end
    for (input, counts) in ((1:4, [1, 2, 3, 4]), (2:2:6, [2, 4, 6]),
            ([2, 5, 2], [2, 5]), ([5], [5]), ([1], [1]), (Int[], Int[]))
        plan = app.precompile_plan(models = [:compositional, :smoothers], components = input)
        @test plan.smoother_blocks == counts
        @test [c.ncomponents for c in plan.compositions] == filter(>(1), counts)
    end
    @test small.cases == app.DEFAULT_CASES
    @test length(small.compositions) == 2
    @test all(spec -> !spec.water && !spec.thermal && spec.eos == :pr, small.compositions)
    full = app.precompile_plan(full = true, components = 1:2)
    @test full.cases == app.PRECOMPILE_CASES
    @test full.olympus && full.smoother_blocks == [1, 2]
    @test length(full.compositions) == 4*length(app.EOS_NAMES)
    for spec in full.compositions
        case = app.precompile_compositional_case(spec.ncomponents;
            eos = spec.eos, water = spec.water, thermal = spec.thermal)
        reservoir = JutulDarcy.reservoir_model(case)
        @test JutulDarcy.number_of_components(reservoir.system) == 2 + spec.water
        @test haskey(reservoir.primary_variables, :ImmiscibleSaturation) == spec.water
        @test haskey(reservoir.primary_variables, :Temperature) == spec.thermal
    end
    selected = app.precompile_plan(models = [:co2brine, :geothermal, :compositional_water],
        eos = [:srk], components = 1:4)
    @test length(selected.cases) == 5
    @test length(selected.compositions) == 3
    @test all(spec -> spec.water && spec.eos == :srk, selected.compositions)
end

@testset "File-only precompilation" begin
    app = PrecompileWorkloads
    mktempdir() do dir
        deck = joinpath(@__DIR__, "data", "OLYMPUS_SMALL.DATA")
        script = joinpath(dir, "model.jl")
        write(joinpath(dir, "input.jl"), "input = ones(100)")
        write(script, """
            using Jutul, JutulDarcy
            include("input.jl")
            case = JutulDarcy.setup_mini_wellcase(:immiscible_2ph; nstep = 2)
            """)
        missing_case = joinpath(dir, "missing.jl")
        write(missing_case, "x = 1")
        load(path) = app.load_case(path, ".jl"; verbose = false, split_wells = false)
        @test load(script) isa JutulCase
        @test_throws ArgumentError load(missing_case)

        # Inspect the child module retained during incremental compilation.
        owner = Module()
        probe = joinpath(dir, "probe.jl")
        write(probe, read(script, String) * "\nparentmodule(@__MODULE__).record(@__MODULE__)")
        scope = Ref{Module}()
        Core.eval(owner, :(record(m) = ($scope[] = m)))
        for fail in (false, true)
            function simulate(case)
                @test length(case.dt) == 1
                @test length(scope[].input) == 100
                fail && error("simulation failed")
            end
            if fail
                @test_throws ErrorException app.warmup_script(simulate, owner, probe)
            else
                app.warmup_script(simulate, owner, probe)
            end
            @test isnothing(Base.invokelatest(getproperty, scope[], :case))
            @test isnothing(Base.invokelatest(getproperty, scope[], :input))
        end
        @test_throws ArgumentError app.precompile_file_path(joinpath(dir, "missing.DATA"))
        seen = Int[]
        function record(case, folder, mode)
            @test length(case.dt) == 1
            @test isdir(folder)
            push!(seen, length(case.state0[:Reservoir][:Pressure]))
        end
        app.precompile_simulations(:ka; models = [], files = [script, deck],
            normalize_model = true, run_case = record)
        @test seen == [3, 4]
        @test_throws ArgumentError app.load_precompile_file(missing_case)
        function failed_workload()
            JutulDarcy.precompile_workloads(:default; models = [], files = [missing_case])
        end
        withenv("CI" => "true") do
            @test_throws ArgumentError failed_workload()
            warn_only(case, dir, mode) = @warn "warmup warning"
            @test_throws "warmup warning" JutulDarcy.precompile_workloads(:default;
                models = [], files = [script], run_case = warn_only)
        end
        withenv("CI" => nothing) do
            @test_logs (:warn, "JutulDarcy precompilation failed") failed_workload()
        end
        @test_throws ArgumentError app.precompile_simulations(:default;
            strict = true, models = [], files = [missing_case], run_case = record)
        @test_logs (:warn, "JutulDarcy precompilation failed") app.precompile_simulations(
            :default; strict = false, models = [], files = [missing_case, script], run_case = record)
        @test seen == [3, 4, 3]
    end
end

@testset "Precompile settings" begin
    @test_throws ArgumentError set_precompile(mode = :bad)
    @test_throws ArgumentError set_precompile(components = 0)
    @test_throws ArgumentError set_precompile(components = true)
end

@testset "Optional model normalization" begin
    app = JutulDarcy.PrecompileWorkloads
    plain = app.precompile_case(:immiscible_2ph, false)
    case = JutulDarcy.setup_mini_wellcase(:immiscible_2ph; nstep = 1,
        normalize_model = true, extra_outputs = true)
    reservoir = JutulDarcy.reservoir_model(case)
    @test !haskey(JutulDarcy.reservoir_model(plain).secondary_variables, :CapillaryPressure)
    @test :CapillaryPressure in reservoir.output_variables
    @test !haskey(case.parameters[:Reservoir], :FluidVolume)
    @test case.parameters[:Reservoir][:StaticFluidVolume] == plain.parameters[:Reservoir][:FluidVolume]
    @test all(iszero, reservoir.secondary_variables[:FluidVolume].expansion)
    volume = 1.25 .* plain.parameters[:Reservoir][:FluidVolume]
    overrides = Dict(:Reservoir => Dict(:FluidVolume => volume))
    custom = JutulDarcy.setup_mini_wellcase(:immiscible_2ph; nstep = 1,
        normalize_model = true, parameters = overrides)
    @test custom.parameters[:Reservoir][:StaticFluidVolume] == volume
    @test haskey(overrides[:Reservoir], :FluidVolume)
    pc = reservoir.secondary_variables[:CapillaryPressure]
    @test only(only(pc.pc))(0.4) == 0.0
    single = app.precompile_case(:single_phase, false; normalize_model = true)
    @test !haskey(JutulDarcy.reservoir_model(single).secondary_variables, :CapillaryPressure)
    # A supplied curve must win even when normalization is requested.
    path = joinpath(@__DIR__, "data", "OLYMPUS_SMALL.DATA")
    data = JutulDarcy.GeoEnergyIO.parse_data_file(path; silent = true)
    for table in data["PROPS"]["SWOF"]
        table[:, 4] .= [2e4, 1e4, 0.0]
    end
    supplied = setup_case_from_data_file(data; normalize_model = true, verbose = false)
    vars = JutulDarcy.reservoir_model(supplied).secondary_variables
    curve = vars[:CapillaryPressure]
    @test first(only(curve.pc))(0.35) ≈ -1e4
    JutulDarcy.normalize_reservoir_variables!(supplied.model)
    @test vars[:CapillaryPressure] === curve

    for normalized in (false, true)
        deck = app.precompile_case(:deck_olympus, false; normalize_model = normalized)
        vars = JutulDarcy.reservoir_model(deck).secondary_variables
        @test haskey(vars, :CapillaryPressure) == normalized
        @test !all(iszero, vars[:FluidVolume].expansion)
    end
end

@testset "Single-phase precompilation" begin
    @test isnothing(JutulDarcy.precompile_workloads(:default; strict = true,
        models = [:single_phase], files = []))
end

@testset "Simulator construction ($mode)" for mode in (:default, :ka)
    app = JutulDarcy.PrecompileWorkloads
    function check_simulator(case)
        sim, config = setup_reservoir_simulator(case; mode, info_level = -1)
        @test !isnothing(config[:linear_solver])
        @test length(sim.storage.state[:Reservoir][:Pressure]) == length(case.state0[:Reservoir][:Pressure])
    end
    for (physics, thermal) in app.PRECOMPILE_CASES
        # Keep CI on small, local fixtures.
        physics in (:deck_spe1, :deck_spe9) && continue
        @testset "$physics thermal=$thermal" begin
            check_simulator(app.precompile_case(physics, thermal; normalize_model = true))
        end
    end
    for nc in 2:3
        check_simulator(app.precompile_compositional_case(nc))
    end
end

@testset "AFI warmup input" begin
    path = JutulDarcy.GeoEnergyIO.test_input_file_path("OLYMPUS_25_AFI_RESQML", "OLYMPUS_25.afi")
    case = JutulDarcy.PrecompileWorkloads.load_precompile_file(path; normalize_model = true)
    @test only(case.dt) > 0
    @test !isempty(case.state0[:Reservoir][:Pressure])
    @test haskey(JutulDarcy.reservoir_model(case).secondary_variables, :CapillaryPressure)
end
