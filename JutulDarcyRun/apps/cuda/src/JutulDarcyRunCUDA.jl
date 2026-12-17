module JutulDarcyRunCUDA

import JutulDarcy
using JutulDarcy.JutulDarcyRun: run_cli
import CUDA

device_available() = CUDA.functional() && CUDA.has_cuda_gpu()

function check_device()
    device_available() ||
        throw(ArgumentError("No functional CUDA device found. jdrun-cuda requires a CUDA-capable GPU and driver."))
    return nothing
end

function (@main)(args)
    return run_cli(args, "jdrun-cuda", :ka_cuda; check_device)
end
julia_main()::Cint = main(ARGS)

precompile(main, (Vector{String},))

end
