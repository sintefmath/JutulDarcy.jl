module JutulDarcyAMDGPUExt
    using JutulDarcy, AMDGPU

    JutulDarcy.kernel_abstractions_backend(::Val{:ka_amd}) = AMDGPU.ROCBackend()

    using PrecompileTools: @compile_workload
    function precompile_workloads(; kwarg...)
        if JutulDarcy.PRECOMPILE_GPU && AMDGPU.functional() && AMDGPU.has_rocm_gpu()
            JutulDarcy.precompile_workloads(:ka_amd; kwarg...)
        end
    end
    @compile_workload begin
        precompile_workloads(; owner = @__MODULE__)
    end
end
