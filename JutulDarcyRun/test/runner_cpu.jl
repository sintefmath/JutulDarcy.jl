using Test, Jutul, JutulDarcy
using JutulDarcyRun

@testset "CPU runner ($mode)" for mode in (:default, :ka)
    mktempdir() do dir
        deck = joinpath(pkgdir(JutulDarcy), "test", "data", "OLYMPUS_SMALL.DATA")
        script = joinpath(dir, "model.jl")
        write(script, """
            using Jutul, JutulDarcy
            case = JutulDarcy.setup_mini_wellcase(:immiscible_2ph; nstep = 2,
                total_time = 60.0, block_backend = true)
        """)
        @test isnothing(JutulDarcy.PrecompileWorkloads.precompile_simulations(mode;
            run_case = JutulDarcyRun.warmup_case,
            strict = true, models = [], files = [deck, script], normalize_model = true))

        args = [deck, "--output-path", dir, "--number-of-steps", "1",
            "--normalize-model", "--csv", "--info-level", "-1", "--header", "false"]
        csv = mkdir(joinpath(dir, "CSV"))
        write(joinpath(csv, "notes.txt"), "keep")
        @test JutulDarcyRun.run_cli(args, "jdrun", mode) == 0
        @test read(joinpath(csv, "notes.txt"), String) == "keep"
        for ext in ("EGRID", "SMSPEC", "UNSMRY", "UNRST")
            @test filesize(joinpath(dir, "OLYMPUS_SMALL.$ext")) > 0
        end
        @test length(readlines(joinpath(dir, "CSV", "FIELD.csv"))) == 2
    end
end
