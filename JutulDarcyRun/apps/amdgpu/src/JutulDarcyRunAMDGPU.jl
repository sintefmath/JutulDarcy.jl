module JutulDarcyRunAMDGPU

import JutulDarcy
using JutulDarcy.JutulDarcyRun: run_cli
import AMDGPU

device_available() = AMDGPU.functional() && AMDGPU.has_rocm_gpu()

function check_device()
    device_available() ||
        throw(ArgumentError("No functional ROCm device found. jdrun-amdgpu requires a ROCm-compatible GPU and driver."))
    return nothing
end

function (@main)(args)
    return run_cli(args, "jdrun-amdgpu", :ka_amd; check_device)
end
julia_main()::Cint = main(ARGS)

precompile(main, (Vector{String},))

end
