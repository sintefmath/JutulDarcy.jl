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
