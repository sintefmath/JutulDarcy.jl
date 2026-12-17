# Use the same preference implementation as the existing workload macros.
using PrecompileTools.Preferences: Preferences, @load_preference

const PRECOMPILE_MODE = Symbol(@load_preference("precompile_mode", "default"))
const PRECOMPILE_MPI = @load_preference("precompile_mpi", false)
const PRECOMPILE_GUI = @load_preference("precompile_gui", false)
const PRECOMPILE_GPU = @load_preference("precompile_gpu", false)
const PRECOMPILE_COMPONENTS = @load_preference("precompile_components", 1:3)
const PRECOMPILE_FULL = @load_preference("precompile_full", false)
const PRECOMPILE_NORMALIZED = @load_preference("precompile_normalized", false)

function precompile_selection(value, choices, name)
    value in (:auto, "auto") && return :auto
    values = value isa Union{Symbol,AbstractString} ? (value,) : value
    selected = unique(Symbol[Symbol(v) for v in values])
    for key in selected
        key in choices || throw(ArgumentError("Unknown $name $key. Choose from $(join(choices, ", "))"))
    end
    return selected
end

const PRECOMPILE_MODELS = precompile_selection(@load_preference("precompile_models", "auto"),
    PrecompileWorkloads.MODEL_NAMES, "model")
const PRECOMPILE_EOS = precompile_selection(@load_preference("precompile_eos", "auto"),
    PrecompileWorkloads.EOS_NAMES, "EOS")
const PRECOMPILE_FILES = String.(@load_preference("precompile_files", String[]))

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
  Choose the solver for each actual simulation separately.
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
    isnothing(mpi) || push!(settings, "precompile_mpi" => mpi)
    isnothing(gui) || push!(settings, "precompile_gui" => gui)
    isnothing(gpu) || push!(settings, "precompile_gpu" => gpu)
    isnothing(full) || push!(settings, "precompile_full" => full)
    isnothing(normalize_model) || push!(settings, "precompile_normalized" => normalize_model)
    if !isempty(settings)
        set_runner_preferences(Base.active_project(), settings; launchers)
        @info "Restart Julia to apply JutulDarcy precompile preferences."
    end
    return nothing
end

function precompile_runner(mode; owner = nothing, run_case = nothing, strict = false)
    PrecompileWorkloads.precompile_simulations(mode; strict, run_case, owner,
        models = PRECOMPILE_MODELS, eos = PRECOMPILE_EOS, files = PRECOMPILE_FILES,
        components = PRECOMPILE_COMPONENTS, full = PRECOMPILE_FULL,
        normalize_model = PRECOMPILE_NORMALIZED)
end

function precompile_workloads(; strict = false, owner = nothing, run_case = nothing)
    for mode in (:default, :ka)
        if PRECOMPILE_MODE in (mode, :both)
            precompile_runner(mode; strict, owner, run_case)
        end
    end
end

@compile_workload begin
    precompile_workloads(; owner = @__MODULE__)
end
