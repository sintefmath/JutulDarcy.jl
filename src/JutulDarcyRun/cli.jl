const STANDALONE_PRECONDITIONERS = (:ilu0, :dilu, :jacobi, :spai0)
const CPR_REBUILD_OPTIONS = (:amg_rebuild_tolerance, :update_type, :update_type_partial,
    :update_interval, :update_interval_partial, :partial_update)

function commandline_settings(command, mode)
    gpu = mode in (:ka_cuda, :ka_amd)
    choices(values) = "{" * join(values, ",") * "}"
    methods = (:newton, :nldd)
    linear_solvers = (:gmres, :fgmres, :bicgstab)
    preconditioners = (:cprw, :cpr, STANDALONE_PRECONDITIONERS...)
    global_smoothers = (:dilu, :ilu0, :ilu, :jacobi, :spai0, :vendor_ilu, :ka_ilu0, :ka_dilu, :ka_spai0)
    amg_update_types = (:memory, :sparsity, :partial_sparsity, :partial_operators, :operators)
    cpr_update_intervals = (:once, :iteration, :ministep, :step)
    timestep_selectors = (:auto, :iteration, :none)
    # Leave delegated options unset so case and solver defaults still apply.
    input_default(key) = JutulDarcy.reservoir_simulation_input_defaults(nothing, key)
    settings = ArgParseSettings(
        prog = command,
        usage = "usage: $command [options] filename",
        description = "Run a JutulDarcy reservoir simulation and export unified Eclipse results.",
        version = string(pkgversion(@__MODULE__)),
        add_version = true,
        autofix_names = true,
    )
    # Use the same choices for help and validation unless the backend has a
    # more specific error handled by simulation_kwargs.
    option(name, help; kwargs...) = add_arg_table!(settings, name, Dict{Symbol,Any}(:help => help, kwargs...))
    function choice(name, values, help; shown = values, default = nothing)
        option(name, help; arg_type = Symbol, metavar = choices(shown), default, range_tester = x -> x in values)
    end
    toggle(name, help; default = nothing) = option(name, help; arg_type = Bool, metavar = "{true,false}", default)
    flag(name, help) = option(name, help; action = :store_true)
    function number(name, type, unit, help; valid = x -> isfinite(x) && x > 0, default = nothing)
        option(name, help; arg_type = type, metavar = "<$unit>", range_tester = valid, default)
    end

    option("filename", "Eclipse .DATA deck, .AFI file, or Julia .jl script defining a JutulCase named case"; required = true)

    add_arg_group!(settings, "Linear and nonlinear solvers")
    if mode in (:default, :mpi)
        choice("--method", methods, "Nonlinear method"; default = :newton)
    end
    choice("--linear-solver", linear_solvers, gpu ? "Krylov solver" : "Krylov solver. Default is gmres.";
        default = gpu ? :fgmres : nothing)
    toggle("--single-precision-linear-solver", gpu ?
        "Use Float32. Defaults to true with FGMRES and false with other solvers." :
        "Use Float32 with FGMRES on CPU KA"; default = gpu ? nothing : false)
    allowed = gpu ? filter(!=(:jacobi), preconditioners) : preconditioners
    choice("--precond", allowed, mode == :mpi ?
        "Preconditioner. Defaults to cpr for blocks of mass equations or dilu otherwise." :
        "Preconditioner. Defaults to cprw where supported, cpr for other block systems, or dilu for scalar systems.";
        shown = mode == :mpi ? filter(!=(:cprw), allowed) : allowed)
    choice("--global-smoother", global_smoothers, "CPR full-system smoother. Default is dilu.";
        shown = filter(!=(gpu ? :jacobi : :vendor_ilu), global_smoothers))
    number("--amg-rebuild-tolerance", Float64, "fraction",
        "Relative pressure-matrix change needed for a scheduled full KA AMG rebuild (0 always rebuilds). Default is 0.05.";
        valid = x -> x >= 0)
    choice("--update-type", amg_update_types,
        "KA AMG reuse on full updates. Defaults to partial_sparsity with zero rebuild tolerance and memory otherwise.")
    choice("--update-type-partial", amg_update_types, "KA AMG reuse on partial updates. Default is operators.")
    choice("--update-interval", cpr_update_intervals, "Schedule for full CPR updates. Default is ministep.")
    choice("--update-interval-partial", cpr_update_intervals, "Schedule for partial CPR updates. Default is iteration.")
    toggle("--partial-update", "Allow partial CPR updates between full updates. Default is true.")
    number("--ka-workgroupsize", Int, "size", "KernelAbstractions workgroup size. Default is 256.")
    number("--rtol", Float64, "tolerance",
        "Relative linear solver tolerance. Defaults to 0.005 for CPR or CPRW and 0.01 for standalone smoothers.";
        valid = x -> 0 < x < 1)
    number("--tol-cnv", Float64, "tolerance", "CNV tolerance for mass balance. Defaults to deck TUNING or $(input_default(:tol_cnv)).")
    number("--tol-mb", Float64, "tolerance", "Scaled L1 mass balance tolerance. Defaults to deck TUNING or $(input_default(:tol_mb)).")
    number("--tol-dp-well", Float64, "bar", "Well connection pressure drop tolerance in bar. Default is 0.001.")
    number("--tol-factor-final-iteration", Float64, "factor", "Factor applied to tolerances on the final Newton iteration. Default is 1.0.")
    toggle("--relaxation", "Use nonlinear solver damping. Default is false.")
    number("--max-nonlinear-iterations", Int, "iterations", "Maximum Newton iterations before cutting a timestep. Default is 15.";
        valid = x -> 1 <= x <= 10000)
    number("--max-timestep-cuts", Int, "cuts", "Maximum cuts per internal timestep. Default is 25."; valid = x -> 0 <= x <= 10000)
    toggle("--presolve-wells", "Solve wells before each linearization. Default is false.")

    add_arg_group!(settings, "Timestepping")
    number("--number-of-steps", Int, "steps", "Limit the number of report steps. Runs all report steps by default.")
    choice("--timesteps", timestep_selectors, "Adaptive timestep selectors. Default is auto. Step limits and cuts still apply.")
    number("--timesteps-target-iterations", Int, "iterations", "Target Newton iterations for timestep selection. Default is 8.")
    number("--timesteps-target-ds", Float64, "fraction",
        "Target saturation change as a fraction (requires jdrun-hypre and auto timestepping). Disabled by default.";
        valid = x -> 0 < x <= 1)
    number("--initial-timestep", Float64, "days",
        "Initial timestep in days. Defaults to deck TUNING or $(input_default(:initial_dt) / si_unit(:day)) day.")
    number("--max-timestep", Float64, "days",
        "Maximum timestep in days. Defaults to deck TUNING or $(input_default(:max_timestep) / si_unit(:day)) days.";
        valid = x -> x > 0)

    add_arg_group!(settings, "Input setup")
    gpu && toggle("--wells-on-device", "Merge similar wells and evaluate them on the GPU"; default = true)
    flag("--normalize-model", "Add missing zero-compressibility and zero-capillary laws for DATA or AFI input")
    flag("--skip-tracers", "Skip tracer transport in Eclipse .DATA decks")

    add_arg_group!(settings, "Output and printing")
    option("--output-path", "Output directory (defaults to <case>_jutul_output next to the input file)"; metavar = "<directory>")
    flag("--vtk", "Also export reservoir states as a ParaView VTK time series")
    flag("--csv", "Write field, well and group summary tables in CSV/ in SI units")
    flag("--output-substates", "Include internal timesteps in restart, summary, CSV and VTK output (single process)")
    toggle("--header", "Print the JutulDarcy logo and project links at startup"; default = true)
    number("--info-level", Float64, "level", "Simulation verbosity. Fractional levels are accepted. Use -1 for quiet.";
        valid = x -> true, default = 1.0)
    number("--report-level", Int, "level", "Internal Jutul report detail (0 for compact statistics, 1 or higher for iteration details)";
        valid = x -> x >= 0, default = 0)
    flag("--verbose", "Show additional input setup information")
    flag("--print-wells", "Print well results after simulation")
    return settings
end

function parse_commandline(argv, command, mode)
    return parse_args(argv, commandline_settings(command, mode); as_symbols = true)
end

function solver_smoother(args, mode)
    precond = args[:precond]
    smoother = args[:global_smoother]
    if precond in STANDALONE_PRECONDITIONERS
        isnothing(smoother) || throw(ArgumentError(
            "--global-smoother applies to CPR. Use --precond alone to select a standalone smoother."))
        smoother = precond
    end
    gpu = mode in (:ka_cuda, :ka_amd)
    smoother == :vendor_ilu && !gpu && throw(ArgumentError("--global-smoother vendor_ilu requires a GPU launcher"))
    smoother == :jacobi && gpu && throw(ArgumentError("Jacobi is available on CPU backends"))
    smoother = something(smoother, :dilu)
    if smoother == :dilu
        return :ka_dilu
    elseif smoother == :jacobi && mode == :ka
        # KA CPU uses host vectors, but its symbolic smoother factory has no Jacobi entry.
        return JacobiPreconditioner()
    elseif smoother == :ilu
        return :ilu0
    end
    return smoother
end

function simulation_kwargs(args, mode)
    method = get(args, :method, :newton)
    if !isnothing(args[:timesteps_target_ds])
        mode == :default || throw(ArgumentError("--timesteps-target-ds requires jdrun-hypre"))
        something(args[:timesteps], :auto) == :auto ||
            throw(ArgumentError("--timesteps-target-ds requires --timesteps auto"))
    end
    if !isnothing(args[:timesteps_target_iterations]) && args[:timesteps] == :none
        throw(ArgumentError("--timesteps-target-iterations requires --timesteps auto or iteration"))
    end
    if mode == :mpi
        args[:precond] == :cprw && throw(ArgumentError("MPI supports --precond cpr for pressure preconditioning"))
        args[:output_substates] && throw(ArgumentError("MPI output supports report steps only"))
    end
    kwarg = Dict{Symbol, Any}(
        :mode => mode,
        :method => method,
        :info_level => args[:info_level],
        :report_level => args[:report_level],
        :output_substates => args[:output_substates],
        :error_on_incomplete => true,
    )
    for key in (:linear_solver, :precond, :rtol, :tol_cnv, :tol_mb, :tol_dp_well,
            :tol_factor_final_iteration, :relaxation, :max_nonlinear_iterations,
            :max_timestep_cuts, :presolve_wells, :timesteps, :ka_workgroupsize)
        value = args[key]
        isnothing(value) || (kwarg[key] = value)
    end
    if mode != :mpi
        get!(kwarg, :precond, :cprw)
    end
    solver = args[:linear_solver]
    gpu = mode in (:ka_cuda, :ka_amd)
    if gpu
        kwarg[:wells_on_device] = args[:wells_on_device]
    end
    fgmres_compatible = isnothing(solver) || solver == :fgmres
    single_precision = something(args[:single_precision_linear_solver], gpu && fgmres_compatible)
    if single_precision
        (gpu || mode == :ka) || throw(ArgumentError(
            "Single precision linear solving requires a KernelAbstractions backend"))
        fgmres_compatible || throw(ArgumentError("Single precision linear solving requires FGMRES"))
        kwarg[:single_precision_linear_solver] = true
    end
    for (key, value, scale) in (
            (:target_its, args[:timesteps_target_iterations], 1),
            (:target_ds, args[:timesteps_target_ds], 1),
            (:initial_dt, args[:initial_timestep], si_unit(:day)),
            (:max_timestep, args[:max_timestep], si_unit(:day)))
        isnothing(value) || (kwarg[key] = value * scale)
    end
    smoother_type = solver_smoother(args, mode)
    linear_solver_arg = (; smoother_type)
    if mode in (:default, :mpi)
        kwarg[:linear_solver_backend] = :cpu
        linear_solver_arg = merge(linear_solver_arg, (; amg_type = :hypre))
    end
    kwarg[:linear_solver_arg] = (; linear_solver_arg...,
        (key => args[key] for key in CPR_REBUILD_OPTIONS if !isnothing(args[key]))...)
    return kwarg
end

function run_mpi_case end

function run_cli(argv, command, mode; check_device = nothing)
    run_case = mode == :mpi ? run_mpi_case : run_serial_case
    args = parse_commandline(argv, command, mode)
    try
        if mode == :mpi && isnothing(Base.get_extension(JutulDarcy, :JutulDarcyPartitionedArraysExt))
            throw(ArgumentError("Load MPI, PartitionedArrays and HYPRE before using MPI mode."))
        end
        path = abspath(args[:filename])
        isfile(path) || throw(ArgumentError("Input file does not exist: $path"))
        name, extension = splitext(basename(path))
        extension = lowercase(extension)
        extension in (".data", ".afi", ".jl") ||
            throw(ArgumentError("Expected a .DATA, .AFI, or .jl input file, got $path"))

        args[:normalize_model] && extension == ".jl" && throw(ArgumentError("Set normalize_model in the Julia script"))
        kwarg = simulation_kwargs(args, mode)
        !args[:skip_tracers] || extension == ".data" ||
            throw(ArgumentError("--skip-tracers applies to Eclipse .DATA input"))

        output_dir = args[:output_path]
        output_dir = isnothing(output_dir) ? joinpath(dirname(path), name * "_jutul_output") : abspath(output_dir)
        isnothing(check_device) || check_device()
        run_case(path, extension, output_dir, name, mode, args; kwarg)
    catch err
        if err isa ArgumentError && !args[:verbose]
            println(stderr, command, ": ", err.msg)
            return 1
        end
        rethrow()
    end
    return 0
end
