using Test, JutulDarcy, Jutul
using JutulDarcy: JutulDarcyRun

@testset "Precompile selections" begin
    app = JutulDarcyRun
    @test_throws ArgumentError set_precompile(models = [:unknown])
    @test_throws ArgumentError set_precompile(eos = :unsupported)
    @test_throws ArgumentError set_precompile(files = [(@__FILE__) * ".missing"])
    small = app.precompile_plan()
    for invalid in ([0], [2, -1], [true], [2.5], "1:3")
        @test_throws ArgumentError set_precompile(components = invalid)
    end
    for (input, counts) in ((1:4, [1, 2, 3, 4]), (4, [1, 2, 3, 4]), (2:2:6, [2, 4, 6]),
            ([2, 5, 2], [2, 5]), ([5], [5]), ([1], [1]), (Int[], Int[]))
        plan = app.precompile_plan(models = [:compositional, :smoothers], components = input)
        @test plan.smoother_blocks == counts
        @test [c.ncomponents for c in plan.compositions] == filter(>(1), counts)
    end
    @test small.cases == app.DEFAULT_CASES
    @test length(small.compositions) == 2
    @test all(spec -> !spec.water && !spec.thermal && spec.eos == :pr, small.compositions)
    full = app.precompile_plan(full = true, components = 2)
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
    selected = app.precompile_plan(models = [:ccs, :geothermal, :compositional_water],
        eos = [:srk], components = 4)
    @test length(selected.cases) == 5
    @test length(selected.compositions) == 3
    @test all(spec -> spec.water && spec.eos == :srk, selected.compositions)
end

@testset "File-only precompilation" begin
    app = JutulDarcyRun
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
        function record(case, folder, name, args)
            @test length(case.dt) == 1
            @test isdir(folder)
            push!(seen, length(case.state0[:Reservoir][:Pressure]))
        end
        app.precompile_simulations(:ka, "jdrun-ka"; models = [], files = [script, deck],
            normalize_model = true, run_case = record)
        @test seen == [3, 4]
        @test_throws ArgumentError app.load_precompile_file(missing_case)
        @test_throws ArgumentError app.precompile_simulations(:default, "jdrun";
            strict = true, models = [], files = [missing_case], run_case = record)
        @test_logs (:warn, "JutulDarcy precompilation failed") app.precompile_simulations(
            :default, "jdrun"; strict = false, models = [], files = [missing_case, script], run_case = record)
        @test seen == [3, 4, 3]
    end
end
