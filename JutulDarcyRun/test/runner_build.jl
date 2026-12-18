using JutulDarcy
using Test, TOML

include("../executables/stage.jl")

@testset "Standalone simulator build inputs" begin
    mktempdir() do root
        source = pkgdir(JutulDarcy)
        cp(joinpath(source, "Project.toml"), joinpath(root, "Project.toml"))
        mkpath(joinpath(root, "JutulDarcyRun"))
        cp(joinpath(source, "JutulDarcyRun", "Project.toml"), joinpath(root, "JutulDarcyRun", "Project.toml"))
        for (src, dest) in zip(JutulDarcy.launcher_projects(source), JutulDarcy.launcher_projects(root))
            mkpath(dirname(dest))
            cp(src, dest)
            cp(joinpath(dirname(src), "src"), joinpath(dirname(dest), "src"))
        end
        project = joinpath(root, "Project.toml")
        settings = ["precompile_mode" => "ka", "precompile_gpu" => true, "precompile_gui" => true,
            "precompile_components" => [2, 5], "precompile_models" => ["geothermal"],
            "precompile_files" => ["case.jl"]]
        JutulDarcy.set_runner_preferences(project, settings; root)
        package_project = TOML.parsefile(project)
        for app_project in JutulDarcy.launcher_projects(root)
            app = dirname(app_project)
            variant = basename(app)
            app_config = TOML.parsefile(app_project)
            for table in ("deps", "compat")
                @test app_config[table]["Jutul"] == package_project[table]["Jutul"]
            end
            prefs = TOML.parsefile(joinpath(app, "LocalPreferences.toml"))["JutulDarcy"]
            @test all(prefs[k] == v for (k, v) in settings)
            mktempdir() do stage
                package = stage_app(stage, app, app_config)
                staged = TOML.parsefile(joinpath(package, "Project.toml"))
                @test only(keys(staged["apps"])) == "jdrun-$variant"
                @test samefile(staged["sources"]["JutulDarcy"]["path"], root)
                @test haskey(staged["deps"], "Jutul")
                @test samefile(staged["sources"]["JutulDarcyRun"]["path"], joinpath(root, "JutulDarcyRun"))
                entrypoint = joinpath(package, "src", staged["name"] * ".jl")
                @test occursin("using JutulDarcyRun", read(entrypoint, String))
                warmup = write_warmup(stage, 1, staged["name"], joinpath(source, "test", "data", "OLYMPUS_SMALL.DATA"))
                @test occursin(staged["name"] * ".main", read(warmup, String))
                staged_prefs = TOML.parsefile(joinpath(package, "LocalPreferences.toml"))["JutulDarcy"]
                @test pop!(staged_prefs, "precompile_workload") == false
                @test staged_prefs == prefs
                warmup = write_preference_warmup(stage, staged["name"])
                for name in ("JutulDarcy", "ext")
                    @test occursin("$name.precompile_workloads(; strict = true, run_case = JutulDarcyRun.warmup_case)", read(warmup, String))
                end
            end
        end
    end
end
