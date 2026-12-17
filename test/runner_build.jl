using JutulDarcy
using Test, TOML

include("../JutulDarcyRun/executables/stage.jl")

@testset "Standalone simulator build inputs" begin
    repo = abspath(@__DIR__, "..", "JutulDarcyRun")
    for variant in ("hypre", "ka", "cuda", "amdgpu", "mpi")
        app = joinpath(repo, "apps", variant)
        project = TOML.parsefile(joinpath(app, "Project.toml"))
        mktempdir() do stage
            package = stage_app(stage, app, project, repo)
            staged = TOML.parsefile(joinpath(package, "Project.toml"))
            @test only(keys(staged["apps"])) == "jdrun-$variant"
            @test samefile(staged["sources"]["JutulDarcy"]["path"], dirname(repo))
            @test haskey(staged["deps"], "Jutul")
            @test !haskey(staged["deps"], "JutulDarcyRun")
            source = joinpath(package, "src", staged["name"] * ".jl")
            @test occursin("JutulDarcy.JutulDarcyRun", read(source, String))
            warmup = write_warmup(stage, 1, staged["name"], joinpath(@__DIR__, "data", "OLYMPUS_SMALL.DATA"))
            @test occursin(staged["name"] * ".main", read(warmup, String))
        end
    end
end

@testset "Shared launcher preferences" begin
    mktempdir() do root
        source = pkgdir(JutulDarcy)
        cp(joinpath(source, "Project.toml"), joinpath(root, "Project.toml"))
        mkpath(joinpath(root, "JutulDarcyRun"))
        for (src, dest) in zip(JutulDarcy.launcher_projects(source), JutulDarcy.launcher_projects(root))
            mkpath(dirname(dest))
            cp(src, dest)
            cp(joinpath(dirname(src), "src"), joinpath(dirname(dest), "src"))
        end
        project = joinpath(root, "Project.toml")
        settings = ["precompile_mode" => "ka", "precompile_gpu" => true,
            "precompile_models" => ["geothermal"], "precompile_files" => ["case.jl"]]
        JutulDarcy.set_runner_preferences(project, settings; root)
        for app_project in JutulDarcy.launcher_projects(root)
            app = dirname(app_project)
            prefs = TOML.parsefile(joinpath(app, "LocalPreferences.toml"))["JutulDarcy"]
            @test all(prefs[k] == v for (k, v) in settings)
            mktempdir() do stage
                package = stage_app(stage, app, TOML.parsefile(app_project), joinpath(root, "JutulDarcyRun"))
                staged = TOML.parsefile(joinpath(package, "LocalPreferences.toml"))["JutulDarcy"]
                @test pop!(staged, "precompile_workload") == false
                @test staged == prefs
                warmup = write_preference_warmup(stage, TOML.parsefile(app_project)["name"])
                @test occursin("JutulDarcy.precompile_workloads()", read(warmup, String))
            end
        end
    end
end
