module JutulDarcyAMDGPUExt
    using JutulDarcy, AMDGPU

    JutulDarcy.kernel_abstractions_backend(::Val{:ka_amd}) = AMDGPU.ROCBackend()

    using PrecompileTools: @compile_workload
    @compile_workload begin
        if JutulDarcy.PRECOMPILE_GPU && AMDGPU.functional() && AMDGPU.has_rocm_gpu()
            JutulDarcy.precompile_runner(:ka_amd)
        end
    end
end
