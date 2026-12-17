function load_case(path, extension; verbose, split_wells, include_tracers = true, normalize_model = false)
    if extension == ".data"
        case = setup_case_from_data_file(path; verbose, split_wells, include_tracers, normalize_model, parse_arg = (; verbose))
    elseif extension == ".afi"
        case = setup_case_from_afi(path; verbose, split_wells, normalize_model)
    else
        return with_script_case(identity, path)
    end
    case isa JutulCase || throw(ArgumentError("$path must define case as a JutulCase, got $(typeof(case))"))
    return case
end

# Use an unbound parent at runtime so ordinary module defaults (including
# relative include) work without leaving the script attached to Main.
function with_script_case(f, path, scope = Core.eval(Module(), :(module JutulDarcyCase end)))
    Base.include(scope, path)
    return Base.invokelatest() do
        isdefined(scope, :case) || throw(ArgumentError("$path must define a top-level variable named case"))
        case = scope.case
        case isa JutulCase || throw(ArgumentError("$path must define case as a JutulCase, got $(typeof(case))"))
        return f(case)
    end
end

function limit_case(case::JutulCase, limit)
    isempty(case.dt) && throw(ArgumentError("The case has no report steps"))
    if !isnothing(limit) && limit < length(case.dt)
        case = case[1:limit]
    end
    return case
end

function check_solver_layout(case, mode, args)
    reservoir = JutulDarcy.reservoir_model(case)
    is_cell_major(matrix_layout(reservoir.context)) && return nothing
    if mode != :default
        throw(ArgumentError("This backend requires a cell-major case. Set block_backend = true when building the model."))
    end
    if any(key -> !isnothing(args[key]), (:linear_solver, :precond, :global_smoother, :rtol, CPR_REBUILD_OPTIONS...))
        throw(ArgumentError("Krylov solver options require a cell-major case. Set block_backend = true when building the model."))
    end
    return nothing
end

function case_preconditioner(case, args, precond)
    if isnothing(args[:precond]) && precond == :cprw
        reservoir = JutulDarcy.reservoir_model(case)
        if degrees_of_freedom_per_entity(reservoir, Cells()) == 1
            return :dilu
        end
        model = case.model
        grouped = model isa MultiModel && model.groups isa AbstractVector && maximum(model.groups; init = 0) > 1
        # The well pressure map uses off-diagonal CSR blocks and assumes no tracer equations.
        if !grouped || !(reservoir.context isa ParallelCSRContext) || haskey(reservoir.equations, :tracers)
            return :cpr
        end
    end
    return precond
end

function run_serial_case(path, extension, output_dir, name, mode, args; kwarg)
    return with_run_log(output_dir, name, path; header = args[:header]) do
        case = load_case(path, extension; verbose = args[:verbose], split_wells = kwarg[:method] == :nldd,
            include_tracers = !args[:skip_tracers], normalize_model = args[:normalize_model])
        # Julia case scripts can define methods needed by simulator setup and output.
        Base.invokelatest(run_simulation, case, output_dir, name, mode, args; kwarg)
    end
end

function run_simulation(case::JutulCase, output_dir, name, mode, args; kwarg = simulation_kwargs(args, mode))
    case = limit_case(case, args[:number_of_steps])
    check_solver_layout(case, mode, args)
    if get(kwarg, :wells_on_device, false) && case.model isa MultiModel
        try
            case = JutulDarcy.merge_similar_wells(case)
        catch err
            err isa ArgumentError || rethrow()
            kwarg = copy(kwarg)
            kwarg[:wells_on_device] = false
            if args[:info_level] >= 0
                jutul_message("Wells", "Evaluating wells on the CPU. $(err.msg)")
            end
        end
    end
    precond = case_preconditioner(case, args, kwarg[:precond])
    mkpath(output_dir)
    mktempdir(output_dir) do scratch
        native = mkdir(joinpath(scratch, "jutul"))
        result = simulate_reservoir(case; output_path = native, kwarg..., precond)
        publish_output(result, case, scratch, output_dir, name, args)
    end
    return nothing
end
