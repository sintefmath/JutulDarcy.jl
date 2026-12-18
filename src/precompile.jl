# Use the same preference implementation as the existing workload macros.
using PrecompileTools.Preferences: Preferences, @load_preference

default_mode() = Symbol(@load_preference("default_mode", "default"))

"""
    JutulDarcy.set_default_mode(mode)

Set the simulation mode for the active project. For example, use
`JutulDarcy.set_default_mode(:ka)` for KernelAbstractions on CPU and
`JutulDarcy.set_default_mode(:default)` to restore the standard solver.
An explicit `mode` takes precedence. This does not change precompile
workloads or the backend selected by a command-line app.
"""
function set_default_mode(mode::Symbol)
    modes = (:default, :ka, :ka_cpu, :ka_cpu_static, :ka_cuda, :ka_amd, :ka_metal, :mpi, :parray, :debug)
    mode in modes || throw(ArgumentError("Unknown mode $mode. Choose from $(join(modes, ", "))"))
    Preferences.set_preferences!(JutulDarcy, "default_mode" => String(mode); force = true)
    return nothing
end

const PRECOMPILE_MODE = Symbol(@load_preference("precompile_mode", "default"))
const PRECOMPILE_MPI = @load_preference("precompile_mpi", false)
const PRECOMPILE_GUI = @load_preference("precompile_gui", false)
const PRECOMPILE_GPU = @load_preference("precompile_gpu", false)

function precompile_selection(value, choices, name)
    value in (:auto, "auto") && return :auto
    values = value isa Union{Symbol,AbstractString} ? (value,) : value
    selected = unique(Symbol[Symbol(v) for v in values])
    for key in selected
        key in choices || throw(ArgumentError("Unknown $name $key. Choose from $(join(choices, ", "))"))
    end
    return selected
end

const PRECOMPILE_OPTIONS = (
    components = @load_preference("precompile_components", 1:3),
    full = @load_preference("precompile_full", false),
    normalize_model = @load_preference("precompile_normalized", false),
    models = precompile_selection(@load_preference("precompile_models", "auto"), PrecompileWorkloads.MODEL_NAMES, "model"),
    eos = precompile_selection(@load_preference("precompile_eos", "auto"), PrecompileWorkloads.EOS_NAMES, "EOS"),
    files = String.(@load_preference("precompile_files", String[])),
)

function launcher_projects(root)
    apps = joinpath(root, "JutulDarcyRun", "apps")
    return [joinpath(apps, variant, "Project.toml") for variant in ("ka", "hypre", "mpi", "cuda", "amdgpu")]
end

function set_runner_preferences(project, settings; root = pkgdir(JutulDarcy), launchers = nothing)
    targets = [project]
    bundled = [joinpath(root, "Project.toml"); joinpath(root, "JutulDarcyRun", "Project.toml"); launcher_projects(root)]
    if something(launchers, project in bundled)
        # Each launcher has a separate active environment. Only copy the requested
        # keys, leaving preferences for unrelated packages and projects alone.
        append!(targets, bundled)
    end
    for target in unique(targets)
        isfile(target) || throw(ArgumentError("Missing launcher project $target"))
        Preferences.set_preferences!(JutulDarcy, settings...; project_toml = target, force = true)
    end
end

"""
    set_precompile(; mode, gpu, mpi, gui, models, eos, components, full, files, normalize_model, launchers)

Choose which simulations Julia runs when precompiling JutulDarcy.
For example, `set_precompile(files = ["field.DATA"])` adds the first report
step of a deck. Restart Julia after changing settings. Omitted keywords keep
their previous values.

- `mode` selects CPU workloads. Use `:default` for the standard solver, `:ka`
  for KernelAbstractions, `:both` for both or `:none` to skip CPU workloads.
  Use [`JutulDarcy.set_default_mode`](@ref) to select the solver for simulations.
- `gpu=true` adds CUDA or AMDGPU workloads on a working device. `mpi=true`
  adds a single-rank MPI run. Each requires its extension to load.
- `gui=true` precompiles the reservoir, summary, well and field viewers when
  Makie loads. It defaults to false and works independently of `mode`.
- `models` and `eos` accept a symbol or list. With `:auto`, `full=false` selects
  a small set of examples and `full=true` selects all available choices.
- `components` selects EOS component counts and smoother block sizes.
  The default is `1:3`. Use `[5]` for five alone or `1:5` for the range. EOS cases
  start at two components. Files and fixed models keep their own sizes.
- `files` accepts DATA, AFI and trusted Julia scripts defining `case`.
  Use `models=[]` for files only and `files=[]` to clear the list.
- `normalize_model=true` adds missing rock and capillary pressure laws
  during warmup. Set this in the script itself for Julia inputs.
- `launchers=true` shares updates across the checkout, runner and apps.
  This is automatic in those projects. Use `false` for the active project only.
"""
function set_precompile(; mode = nothing, gpu::Union{Nothing,Bool} = nothing,
        mpi::Union{Nothing,Bool} = nothing, gui::Union{Nothing,Bool} = nothing,
        components = nothing,
        models = nothing, eos = nothing, files = nothing, launchers::Union{Nothing,Bool} = nothing,
        full::Union{Nothing,Bool} = nothing,
        normalize_model::Union{Nothing,Bool} = nothing)
    settings = Pair{String,Any}[]
    if !isnothing(mode)
        string(mode) in ("default", "ka", "both", "none") ||
            throw(ArgumentError("mode must be :default, :ka, :both or :none"))
        push!(settings, "precompile_mode" => string(mode))
    end
    if !isnothing(components)
        push!(settings, "precompile_components" => PrecompileWorkloads.component_counts(components))
    end
    for (name, value, choices) in (("models", models, PrecompileWorkloads.MODEL_NAMES),
                                    ("eos", eos, PrecompileWorkloads.EOS_NAMES))
        isnothing(value) && continue
        selected = precompile_selection(value, choices, name)
        push!(settings, "precompile_$name" => (selected === :auto ? "auto" : String.(selected)))
    end
    if !isnothing(files)
        paths = files isa AbstractString ? (files,) : files
        push!(settings, "precompile_files" => unique(String[PrecompileWorkloads.precompile_file_path(p) for p in paths]))
    end
    for (key, value) in pairs((; mpi, gui, gpu, full, normalized = normalize_model))
        isnothing(value) || push!(settings, "precompile_$key" => value)
    end
    if !isempty(settings)
        set_runner_preferences(Base.active_project(), settings; launchers)
        @info "Restart Julia to apply JutulDarcy precompile preferences."
    end
    return nothing
end

strict_precompile() = lowercase(get(ENV, "CI", "false")) in ("true", "1")

# A workload can finish successfully even if a solver or input reader logs a warning.
# Only check the workload's own logs, leaving the process-wide logger untouched.
function check_precompile_warnings(f)
    if !strict_precompile()
        return f()
    end
    io = IOBuffer()
    logger = Base.CoreLogging.SimpleLogger(io, Base.CoreLogging.Warn)
    result = Base.CoreLogging.with_logger(f, logger)
    if position(io) > 0
        error("Warnings or errors during JutulDarcy precompilation:\n", String(take!(io)))
    end
    return result
end

function precompile_workloads(mode; strict = strict_precompile(), kwarg...)
    check_precompile_warnings() do
        PrecompileWorkloads.precompile_simulations(mode; PRECOMPILE_OPTIONS..., strict, kwarg...)
    end
end

function precompile_workloads(; kwarg...)
    for mode in (:default, :ka)
        PRECOMPILE_MODE in (mode, :both) && precompile_workloads(mode; kwarg...)
    end
end

@compile_workload begin
    precompile_workloads(; owner = @__MODULE__)
end
