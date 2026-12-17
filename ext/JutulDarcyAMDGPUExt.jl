module JutulDarcyAMDGPUExt
    using JutulDarcy, AMDGPU

    JutulDarcy.kernel_abstractions_backend(::Val{:ka_amd}) = AMDGPU.ROCBackend()

    using PrecompileTools: @compile_workload
    function precompile_workloads()
        if JutulDarcy.PRECOMPILE_GPU && AMDGPU.functional() && AMDGPU.has_rocm_gpu()
            JutulDarcy.precompile_runner(:ka_amd; owner = @__MODULE__)
        end
    end
    @compile_workload begin
        precompile_workloads()
    end
end
