using Jutul, JutulDarcy, Test
using JutulDarcy: JutulDarcyRun

function options(mode, flags...)
    args = JutulDarcyRun.parse_commandline(["case.jl", "--info-level", "-1", flags...], "jdrun-ka", mode)
    return JutulDarcyRun.simulation_kwargs(args, mode)
end

@testset "Command-line help and verbosity" begin
    app = JutulDarcyRun
    settings = app.commandline_settings("jdrun-ka", :ka)
    help = sprint(io -> app.ArgParse.show_help(io, settings; exit_when_done = false))
    words = join(split(help), " ")
    @test startswith(words, "usage: jdrun-ka [options] filename")
    @test occursin("--update-type {memory,sparsity,partial_sparsity,partial_operators,operators}", words)
    @test occursin("--update-type-partial {memory,sparsity,partial_sparsity,partial_operators,operators}", words)
    @test occursin("--update-interval {once,iteration,ministep,step}", words)
    @test occursin("--update-interval-partial {once,iteration,ministep,step}", words)
    @test occursin("--partial-update {true,false}", words)
    @test occursin("Default is dilu.", words)
    @test occursin("Default is 0.05.", words)
    @test occursin("Defaults to partial_sparsity with zero rebuild tolerance and memory otherwise.", words)
    @test occursin("type: Float64, default: 1.0", words)
    cuda_settings = app.commandline_settings("jdrun-cuda", :ka_cuda)
    cuda_help = sprint(io -> app.ArgParse.show_help(io, cuda_settings; exit_when_done = false))
    @test occursin("default: :fgmres", join(split(cuda_help), " "))
    for mode in (:ka, :default, :mpi, :ka_cuda, :ka_amd)
        args = app.parse_commandline(["case.jl"], "jdrun-ka", mode)
        @test args[:header] === true
        @test args[:info_level] === 1.0
        @test args[:amg_rebuild_tolerance] === nothing
        @test options(mode, "--info-level", "0.5")[:info_level] === 0.5
    end
end

@testset "Quiet deck setup during precompilation" begin
    app = JutulDarcyRun
    deck = joinpath(pkgdir(JutulDarcy), "test", "data", "thermal", "TRACER_SMALL.DATA")
    mktempdir() do dir
        output = joinpath(dir, "setup.log")
        redirect_stdio(; stdout = output, stderr = output) do
            app.load_case(deck, ".data"; verbose = false, split_wells = false)
        end
        @test occursin("RUNSPEC/TRACERS", read(output, String))
        case = redirect_stdio(; stdout = output, stderr = output) do
            app.load_precompile_deck(deck)
        end
        @test case isa JutulCase
        @test isempty(read(output, String))
    end
end

@testset "CPRW default and override" begin
    for mode in (:ka, :default, :ka_cuda, :ka_amd)
        @test options(mode)[:precond] == :cprw
        @test options(mode)[:linear_solver_arg].smoother_type == :ka_dilu
        @test options(mode, "--precond", "cpr")[:precond] == :cpr
    end
    @test !haskey(options(:mpi), :precond)
    @test options(:mpi, "--precond", "cpr")[:precond] == :cpr
    case = JutulDarcy.setup_mini_wellcase(:immiscible_2ph; nstep = 1)
    for mode in (:ka, :default)
        _, config = setup_reservoir_simulator(case; options(mode)...)
        @test config[:linear_solver].preconditioner.variant == :cprw
    end
    single = JutulDarcy.setup_mini_wellcase(:single_phase; nstep = 1, block_backend = true)
    args = JutulDarcyRun.parse_commandline(["case.jl"], "jdrun-ka", :ka)
    @test JutulDarcyRun.case_preconditioner(case, args, :cprw) == :cprw
    @test JutulDarcyRun.case_preconditioner(single, args, :cprw) == :dilu
    tracer = JutulDarcyRun.precompile_case(:deck_tracer, false)
    @test JutulDarcyRun.case_preconditioner(tracer, args, :cprw) == :cpr
    csc = JutulDarcy.setup_mini_wellcase(:immiscible_2ph; nstep = 1, backend = :csc)
    @test JutulDarcyRun.case_preconditioner(csc, args, :cprw) == :cpr
end

@testset "Standalone preconditioners" begin
    case = JutulDarcy.setup_mini_wellcase(:immiscible_2ph; nstep = 1)
    for mode in (:ka, :default)
        for (name, expected) in (
                ("ilu0", mode == :ka ? Jutul.KASmootherPreconditioner : Jutul.ILUZeroPreconditioner),
                ("jacobi", Jutul.JacobiPreconditioner),
                ("dilu", Jutul.KASmootherPreconditioner),
                ("spai0", mode == :ka ? Jutul.KASmootherPreconditioner : Jutul.SPAI0Preconditioner),
            )
            _, config = setup_reservoir_simulator(case; options(mode, "--precond", name)...)
            preconditioner = config[:linear_solver].preconditioner
            @test preconditioner isa expected
            if name == "dilu"
                @test preconditioner.config isa Jutul.KAPreconditioners.DILU
            elseif name == "spai0" && mode == :ka
                @test preconditioner.config isa Jutul.KAPreconditioners.SPAI0
            end
        end
    end
end

@testset "Backend-specific options" begin
    @test_throws ArgumentError options(:mpi, "--precond", "cprw")
    @test_throws ArgumentError options(:mpi, "--output-substates")
    @test_throws ArgumentError options(:ka, "--global-smoother", "vendor_ilu")
    @test_throws ArgumentError options(:ka, "--precond", "jacobi", "--global-smoother", "dilu")
    @test_throws ArgumentError options(:default, "--timesteps", "none", "--timesteps-target-iterations", "8")
    @test_throws ArgumentError options(:default, "--timesteps", "iteration", "--timesteps-target-ds", "0.05")
    @test_throws ArgumentError options(:ka, "--linear-solver", "gmres", "--single-precision-linear-solver", "true")
    @test options(:default, "--timesteps-target-ds", "0.05")[:target_ds] == 0.05
    @test options(:ka_cuda)[:single_precision_linear_solver]
    @test options(:ka_cuda, "--single-precision-linear-solver", "false")[:linear_solver] == :fgmres
    @test !haskey(options(:ka_cuda, "--linear-solver", "gmres"), :single_precision_linear_solver)
    for mode in (:ka_cuda, :ka_amd)
        @test options(mode)[:wells_on_device]
        @test !options(mode, "--wells-on-device", "false")[:wells_on_device]
    end
    @test !haskey(options(:ka), :wells_on_device)
    @test options(:ka, "--ka-workgroupsize", "128")[:ka_workgroupsize] == 128
end

@testset "CPR update settings" begin
    case = JutulDarcy.setup_mini_wellcase(:immiscible_2ph; nstep = 1)
    defaults = options(:ka)[:linear_solver_arg]
    @test keys(defaults) == (:smoother_type,)
    _, config = setup_reservoir_simulator(case; options(:ka, "--amg-rebuild-tolerance", "0")...)
    @test config[:linear_solver].preconditioner.pressure_precond.reuse == :partial_sparsity

    kwarg = options(:ka, "--amg-rebuild-tolerance", "0.1", "--update-type", "sparsity",
        "--update-type-partial", "partial_operators", "--update-interval", "step",
        "--update-interval-partial", "ministep", "--partial-update", "false")
    _, config = setup_reservoir_simulator(case; kwarg...)
    cpr = config[:linear_solver].preconditioner
    @test cpr.amg_rebuild_tolerance == 0.1
    @test cpr.pressure_precond.reuse == :sparsity
    @test cpr.pressure_precond.reuse_partial == :partial_operators
    @test cpr.update_interval == :step
    @test cpr.update_interval_partial == :ministep
    @test !cpr.partial_update
end

@testset "Restart well completions" begin
    app = JutulDarcyRun
    geo = JutulDarcy.GeoEnergyIO
    mktempdir() do dir
        deck = read(joinpath(@__DIR__, "data", "OLYMPUS_SMALL.DATA"), String)
        path = joinpath(dir, "case.DATA")
        write(path, replace(deck, "\nPROPS" => "\nACTNUM\n 1 1 0 1 /\nPROPS"))
        case = app.load_case(path, ".data"; verbose = false, split_wells = false)
        (; dims, cell_map) = JutulDarcy.StandardOutput.grid_layout(case)
        @test cell_map == [1, 2, 4]
        pressure(step) = Float32[10, 20, 30] .* step
        for model_case in (case, JutulDarcy.merge_similar_wells(case))
            states = [Dict{Symbol, Any}(:Reservoir => merge(copy(case.state0[:Reservoir]), Dict(:Pressure => pressure(i).*1e5))) for i in 1:2]
            reports = [(ministeps = [(success = true, dt = 86400.0)],) for _ in states]
            raw = Jutul.SimResult(states, reports, Jutul.now())
            time = [86400.0, 172800.0]
            wells = JutulDarcy.WellResults(time, Dict{Symbol, AbstractDict}())
            result = JutulDarcy.ReservoirSimResult(wells, [s[:Reservoir] for s in states], Dict(), time, raw, Dict())
            restart = JutulDarcy.write_standard_restart(result, model_case, joinpath(dir, "CASE"); units = :metric)
            reports, raw = geo.read_restart(restart; extra_out = true)
            @test length(reports) == 2
            for (step, report) in enumerate(reports)
                @test report["PRESSURE"] == pressure(step)
                @test report["days"] == step
                @test length(geo.keyword_values(raw[step], "ZWEL")) == 1
                nwells, ncwmax, niwelz, nzwelz, niconz = report["INTEHEAD"][[17, 18, 25, 28, 33]]
                names = reshape(report["ZWEL"], nzwelz, nwells)
                counts = reshape(report["IWEL"], niwelz, nwells)
                connections = reshape(report["ICON"], niconz, ncwmax, nwells)
                @test counts[5, :] == [1, 1]
                @test Dict(names[1, i] => Tuple(connections[2:4, 1, i]) for i in 1:nwells) ==
                    Dict("I1" => (1, 1, 1), "P1" => (4, 1, 1))
            end
        end
    end
end

@testset "Substates in restart and VTK output" begin
    app = JutulDarcyRun
    mid = Dict{Symbol, Any}(:Pressure => fill(10.0, 4))
    final = Dict{Symbol, Any}(:Pressure => fill(20.0, 4))
    states = [Dict{Symbol, Any}(:Reservoir => final, :substates => [Dict{Symbol, Any}(:Reservoir => mid)])]
    reports = [(ministeps = [(success = true, dt = 4.0), (success = false, dt = 8.0), (success = true, dt = 6.0)],)]
    raw = Jutul.SimResult(states, reports, Jutul.now())
    time = [4.0, 10.0]
    wells = JutulDarcy.WellResults(time, Dict{Symbol, AbstractDict}())
    result = JutulDarcy.ReservoirSimResult(wells, [mid, final], Dict(), time, raw, Dict())
    case = JutulDarcy.setup_mini_wellcase(:single_phase; dims = (4, 1, 1), nstep = 1)
    mktempdir() do dir
        restart = JutulDarcy.write_standard_restart(result, case, joinpath(dir, "CASE"))
        reports = JutulDarcy.GeoEnergyIO.read_restart(restart)
        @test [r["days"]*86400 for r in reports] ≈ time
        @test haskey(only(result.result.states), :substates)
        paths = app.write_vtk_output(result, case, dir, "case")
        @test count(path -> endswith(path, ".vtu") && isfile(path), paths) == 2
        collection = read(joinpath(dir, "case.pvd"), String)
        @test parse.(Float64, [m[1] for m in eachmatch(r"timestep=\"([^\"]+)\"", collection)]) == time
    end
end

@testset "Wide CSV summary tables" begin
    values = Dict(
        "FIELD" => Dict("FPR" => [10.0, 11.0], "FOPT" => [0.0, 1.0]),
        "WELLS" => Dict("P2" => Dict("WBHP" => [3.0, 4.0]),
            "P1" => Dict("WBHP" => [1.0, 2.0], "WOPR" => [0.5, 0.75])),
        "GROUP" => Dict("G1" => Dict("GOPT" => [0.0, 1.0])),
    )
    result = (summary = Dict("VALUES" => values), time = [4.0, 10.0])
    mktempdir() do dir
        JutulDarcy.StandardOutput.write_summary_csv(result, dir)
        @test readdir(dir) == ["FIELD.csv", "GROUP.csv", "WBHP.csv", "WOPR.csv"]
        @test readlines(joinpath(dir, "FIELD.csv")) == ["time_seconds,FOPT,FPR", "4.0,0.0,10.0", "10.0,1.0,11.0"]
        @test readlines(joinpath(dir, "WBHP.csv")) == ["time_seconds,P1,P2", "4.0,1.0,3.0", "10.0,2.0,4.0"]
        @test readlines(joinpath(dir, "WOPR.csv")) == ["time_seconds,P1,P2", "4.0,0.5,", "10.0,0.75,"]
        @test first(readlines(joinpath(dir, "GROUP.csv"))) == "time_seconds,GOPT:G1"
    end
end

@testset "Run log" begin
    mktempdir() do dir
        terminal = joinpath(dir, "terminal.txt")
        redirect_stdio(; stdout = terminal, stderr = terminal) do
            JutulDarcyRun.with_run_log(dir, "case", "input.DATA"; header = true) do
                println("Report step 1")
                println(stderr, "Case diagnostic")
            end
            @test_throws ArgumentError JutulDarcyRun.with_run_log(dir, "failed", "input.DATA") do
                throw(ArgumentError("Invalid input"))
            end
        end
        log = read(joinpath(dir, "case.DBG"), String)
        output = read(terminal, String)
        for message in ("Report step 1", "Case diagnostic")
            @test occursin(message, log)
            @test occursin(message, output)
        end
        @test occursin("Run complete", log)
        @test occursin("█████", log)
        @test occursin("█████", output)
        @test occursin("https://github.com/sintefmath/JutulDarcy.jl", log)
        @test occursin("https://sintefmath.github.io/JutulDarcy.jl/stable/", log)
        @test occursin("https://github.com/sintefmath/JutulDarcyRun.jl", log)
        failed = read(joinpath(dir, "failed.DBG"), String)
        @test occursin("Invalid input", failed)
        @test !occursin("█████", failed)
    end
end

@testset "Krylov layout checks use the reservoir" begin
    args = JutulDarcyRun.parse_commandline(["case.jl", "--linear-solver", "gmres"], "jdrun-mpi", :mpi)
    block = JutulDarcy.setup_mini_wellcase(:immiscible_2ph; nstep = 1, split_wells = true)
    scalar = JutulDarcy.setup_mini_wellcase(:immiscible_2ph; nstep = 1, block_backend = false)
    @test JutulDarcyRun.check_solver_layout(block, :mpi, args) === nothing
    @test_throws ArgumentError JutulDarcyRun.check_solver_layout(scalar, :default, args)
end

@testset "Precompile settings" begin
    @test_throws ArgumentError set_precompile(mode = :bad)
    @test_throws ArgumentError set_precompile(components = 0)
    @test_throws ArgumentError set_precompile(components = true)
end

@testset "Optional model normalization" begin
    app = JutulDarcyRun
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

@testset "Simulator construction ($mode)" for mode in (:default, :ka)
    app = JutulDarcyRun
    args = app.parse_commandline(["case.jl", "--info-level", "-1"], "jdrun", mode)
    function check_simulator(case)
        kw = app.simulation_kwargs(args, mode)
        precond = app.case_preconditioner(case, args, kw[:precond])
        sim, config = setup_reservoir_simulator(case; kw..., precond)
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
