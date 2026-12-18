using ArgParse
using PackageCompiler: create_app
using Pkg
include("stage.jl")

function build_settings()
    settings = ArgParseSettings(
        prog = "julia --project=executables executables/build.jl",
        description = "Build the executable and warm up on the first report step of each supplied case.",
        autofix_names = true,
    )
    @add_arg_table! settings begin
        "variant"
            help = "App to build (hypre, ka, cuda, amdgpu or mpi)"
            required = true
        "--output-path"
            help = "Destination for the executable bundle"
        "--cpu-target"
            help = "Julia CPU target (use generic for wider CPU compatibility)"
            default = "native"
        "--include-lazy-artifacts"
            help = "Bundle lazy dependency artifacts as well, including optional datasets"
            action = :store_true
        "cases"
            help = "Zero or more space-separated .DATA, .AFI or .jl paths, e.g. field.DATA model.jl"
            nargs = '*'
    end
    return settings
end

function build_executable(argv = ARGS)
    args = parse_args(argv, build_settings(); as_symbols = true)
    variant = args[:variant]
    apps = joinpath(dirname(@__DIR__), "apps")
    variant in readdir(apps) || throw(ArgumentError("Unknown app $variant"))
    app = joinpath(apps, variant)
    project = TOML.parsefile(joinpath(app, "Project.toml"))
    command = only(keys(project["apps"]))
    cases = abspath.(args[:cases])
    for path in cases
        isfile(path) || throw(ArgumentError("Case file does not exist: $path"))
        lowercase(splitext(path)[2]) in (".data", ".afi", ".jl") ||
            throw(ArgumentError("Expected a .DATA, .AFI, or .jl case, got $path"))
    end
    destination = abspath(something(args[:output_path], joinpath(@__DIR__, variant, "build", command)))
    isempty(basename(destination)) && (destination = dirname(destination))
    ispath(destination) && throw(ArgumentError("Output path already exists: $destination"))
    parent = mkpath(dirname(destination))

    withenv("JULIA_NUM_THREADS" => get(ENV, "JULIA_NUM_THREADS", "8")) do
        mktempdir() do stage
            package = stage_app(stage, app, project)
            Pkg.activate(package) do
                Pkg.instantiate(; allow_autoprecomp = false)
            end
            workload = String[write_warmup(stage, i, project["name"], path) for (i, path) in enumerate(cases)]
            pushfirst!(workload, write_preference_warmup(stage, project["name"]))
            mktempdir(parent) do build_dir
                bundle = joinpath(build_dir, "bundle")
                create_app(package, bundle;
                    executables = [command => "julia_main"],
                    precompile_execution_file = workload,
                    incremental = true,
                    cpu_target = args[:cpu_target],
                    include_lazy_artifacts = args[:include_lazy_artifacts],
                    sysimage_build_args = `-O3`)
                mv(bundle, destination)
            end
        end
    end
    println("Built ", joinpath(destination, "bin", command * (Sys.iswindows() ? ".exe" : "")))
    return nothing
end

build_executable()
