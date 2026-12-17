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
