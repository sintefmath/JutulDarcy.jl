using TOML

function stage_app(stage, app, project, repo)
    package = joinpath(stage, "app")
    mkdir(package)
    cp(joinpath(app, "src"), joinpath(package, "src"))
    sources = project["sources"]
    for source in values(sources)
        if haskey(source, "path")
            source["path"] = abspath(app, source["path"])
        end
    end

    # Julia case files can import the modeling packages in the standalone bundle.
    runner = TOML.parsefile(joinpath(dirname(repo), "Project.toml"))
    for table in ("deps", "compat")
        project[table]["Jutul"] = runner[table]["Jutul"]
    end
    open(io -> TOML.print(io, project), joinpath(package, "Project.toml"), "w")

    preferences_path = joinpath(app, "LocalPreferences.toml")
    preferences = isfile(preferences_path) ? TOML.parsefile(preferences_path) : Dict{String, Any}()
    # PackageCompiler traces the requested cases instead of running package workloads.
    settings = get!(Dict{String, Any}, preferences, "JutulDarcy")
    settings["precompile_mode"] = "none"
    settings["precompile_gpu"] = false
    settings["precompile_mpi"] = false
    open(io -> TOML.print(io, preferences), joinpath(package, "LocalPreferences.toml"), "w")
    return package
end

function write_warmup(stage, number, package_name, case_path)
    # PackageCompiler runs each file in a fresh process, including when several
    # Julia case scripts define a top-level case or methods with the same name.
    path = joinpath(stage, "warmup-$number.jl")
    open(path, "w") do io
        println(io, "import ", package_name)
        println(io, "include(", repr(joinpath(@__DIR__, "warmup.jl")), ")")
        println(io, "warmup_case(", package_name, ".main, ", repr(case_path), ")")
    end
    return path
end
