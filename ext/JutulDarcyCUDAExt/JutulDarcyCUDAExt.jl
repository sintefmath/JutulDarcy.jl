module JutulDarcyCUDAExt
    using Jutul, JutulDarcy, CUDA, LinearAlgebra, SparseArrays, Adapt
    import Jutul: @tic

    JutulDarcy.kernel_abstractions_backend(::Val{:ka_cuda}) = CUDA.CUDABackend(always_inline = true)

    timeit_debug_enabled() = Jutul.timeit_debug_enabled()

    include("ilu0.jl")
    include("krylov.jl")
    include("cuda_utils.jl")
    include("cpr.jl")

    using PrecompileTools: @compile_workload
    function precompile_workloads(; strict = false, owner = nothing, run_case = nothing)
        if JutulDarcy.PRECOMPILE_GPU && CUDA.functional() && CUDA.has_cuda_gpu()
            JutulDarcy.precompile_runner(:ka_cuda; strict, owner, run_case)
        end
    end
    @compile_workload begin
        precompile_workloads(; owner = @__MODULE__)
    end
end
