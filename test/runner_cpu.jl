using Test, Jutul, JutulDarcy
using JutulDarcy: JutulDarcyRun

@testset "CPU runner ($mode)" for mode in (:default, :ka)
    mktempdir() do dir
        deck = joinpath(@__DIR__, "data", "OLYMPUS_SMALL.DATA")
        script = joinpath(dir, "model.jl")
        write(script, """
            using Jutul, JutulDarcy
            case = JutulDarcy.setup_mini_wellcase(:immiscible_2ph; nstep = 2,
                total_time = 60.0, block_backend = true)
        """)
        @test isnothing(JutulDarcyRun.precompile_simulations(mode, "jdrun";
            strict = true, models = [], files = [deck, script], normalize_model = true))

        args = [deck, "--output-path", dir, "--number-of-steps", "1",
            "--normalize-model", "--csv", "--info-level", "-1", "--header", "false"]
        @test JutulDarcyRun.run_cli(args, "jdrun", mode) == 0
        for ext in ("EGRID", "SMSPEC", "UNSMRY", "UNRST")
            @test filesize(joinpath(dir, "OLYMPUS_SMALL.$ext")) > 0
        end
        @test length(readlines(joinpath(dir, "CSV", "FIELD.csv"))) == 2
    end
end

@testset "AFI warmup input" begin
    path = JutulDarcy.GeoEnergyIO.test_input_file_path("OLYMPUS_25_AFI_RESQML", "OLYMPUS_25.afi")
    case = JutulDarcyRun.load_precompile_file(path; normalize_model = true)
    @test only(case.dt) > 0
    @test !isempty(case.state0[:Reservoir][:Pressure])
    @test haskey(JutulDarcy.reservoir_model(case).secondary_variables, :CapillaryPressure)
end
