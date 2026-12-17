using Preferences: @load_preference, @set_preferences!

const PRECOMPILE_MODE = Symbol(@load_preference("precompile_mode", "default"))
const PRECOMPILE_MPI = @load_preference("precompile_mpi", false)
const PRECOMPILE_GPU = @load_preference("precompile_gpu", false)
const PRECOMPILE_COMPONENTS = @load_preference("precompile_components", 3)
const PRECOMPILE_FULL = @load_preference("precompile_full", false)
const PRECOMPILE_NORMALIZED = @load_preference("precompile_normalized", false)

"""
    set_precompile(; mode, gpu, mpi, components, full, normalize_model)

Configure JutulDarcy precompilation in the active project. Omitted settings
are unchanged. Restart Julia after changing preferences.

- `mode` selects CPU workloads (`:default`, `:ka`, `:both` or `:none`).
- `gpu=true` also runs workloads in CUDA and AMDGPU extensions when a device
  is available. This is independent of CPU mode and defaults to false.
- `mpi=true` enables single-rank MPI workloads in the distributed extension.
- `components` sets the maximum compositional size (default 3, 1 disables
  compositional cases) and the largest smoother block in the full workload.
- `full=true` adds storage, thermal, tracer, additional deck and smoother
  workloads. The default is a smaller set of flow and deck cases.
- `normalize_model=true` builds the workload with normalized reservoir
  variables. It does not change runtime model defaults.
"""
function set_precompile(; mode = nothing, gpu::Union{Nothing,Bool} = nothing,
        mpi::Union{Nothing,Bool} = nothing, components::Union{Nothing,Integer} = nothing,
        full::Union{Nothing,Bool} = nothing,
        normalize_model::Union{Nothing,Bool} = nothing)
    settings = Pair{String,Any}[]
    if !isnothing(mode)
        string(mode) in ("default", "ka", "both", "none") ||
            throw(ArgumentError("mode must be :default, :ka, :both or :none"))
        push!(settings, "precompile_mode" => string(mode))
    end
    if !isnothing(components)
        components > 0 && !(components isa Bool) || throw(ArgumentError("components must be a positive integer"))
        push!(settings, "precompile_components" => Int(components))
    end
    isnothing(mpi) || push!(settings, "precompile_mpi" => mpi)
    isnothing(gpu) || push!(settings, "precompile_gpu" => gpu)
    isnothing(full) || push!(settings, "precompile_full" => full)
    isnothing(normalize_model) || push!(settings, "precompile_normalized" => normalize_model)
    if !isempty(settings)
        @set_preferences!(settings...)
        @info "Restart Julia to apply JutulDarcy precompile preferences."
    end
    return nothing
end

function precompile_runner(mode)
    JutulDarcyRun.precompile_simulations(mode, "jdrun"; strict = false,
        components = PRECOMPILE_COMPONENTS, full = PRECOMPILE_FULL,
        normalize_model = PRECOMPILE_NORMALIZED)
end

@compile_workload begin
    for mode in (:default, :ka)
        if PRECOMPILE_MODE in (mode, :both)
            precompile_runner(mode)
        end
    end
end
