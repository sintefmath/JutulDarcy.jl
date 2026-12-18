using Test

@testset "JutulDarcyRun" begin
    include("runner.jl")
    include("runner_build.jl")
    include("runner_cpu.jl")
end
