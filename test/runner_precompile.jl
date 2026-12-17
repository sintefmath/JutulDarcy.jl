using Test, JutulDarcy, Jutul
using JutulDarcy: JutulDarcyRun

@testset "Precompile selections" begin
    app = JutulDarcyRun
    @test_throws ArgumentError set_precompile(models = [:unknown])
    @test_throws ArgumentError set_precompile(eos = :unsupported)
    @test_throws ArgumentError set_precompile(files = [(@__FILE__) * ".missing"])
    small = app.precompile_plan()
    @test small.cases == app.DEFAULT_CASES
    @test length(small.compositions) == 2
    @test all(spec -> !spec.water && !spec.thermal && spec.eos == :pr, small.compositions)
    full = app.precompile_plan(full = true, components = 2)
    @test full.cases == app.PRECOMPILE_CASES
    @test full.olympus && full.smoothers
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
        write(script, """
            using JutulDarcy
            case = JutulDarcy.setup_mini_wellcase(:immiscible_2ph; nstep = 2)
            """)
        missing_case = joinpath(dir, "missing.jl")
        write(missing_case, "x = 1")
        afi = joinpath(dir, "input.AfI")
        touch(afi)
        @test app.precompile_file_path(afi) == afi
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
            models = [], files = [missing_case], run_case = record)
    end
end
