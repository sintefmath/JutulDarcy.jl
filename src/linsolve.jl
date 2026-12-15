"""
    select_reservoir_linear_solver(model, precond = :cpr; <keyword arguments>)

Set up iterative linear solver for a reservoir model from [`setup_reservoir_model`](@ref).

# Arguments
- `model`: Reservoir model that will linearize the equations for the linear solver
- `precond=:cpr`: Preconditioner type to use. `:cpr` and `:cprw` select
  constrained-pressure-residual variants; smoother-only choices include
  `:ilu0`, `:jacobi`, `:spai0`, `:ka_ilu0`, `:ka_dilu`, and `:ka_spai0`.
- `backend=:auto`: Use the KernelAbstractions solver for a cell-major model
  with a KA context and the CPU/default fallback otherwise. `:ka`, `:cpu`, and
  the legacy transfer-based `:cuda` path can be selected explicitly.
- `v=0`: verbosity (can lead to a large amount of output)
- `solver=:bicgstab`: the symbol of a Krylov.jl solver (typically :gmres or :bicgstab)
- `max_coarse`: max size of coarse level if using AMG
- `amg_type`: pressure AMG variant. The KernelAbstractions backend defaults
  to experimental `:pmis` and also supports `:hmis`, `:ruge_stuben`, and
  `:aggregation`. For device setup and full rebuilds of the pressure hierarchy, use
  `amg_type=:pmis, amg_arg=(reuse=:memory, coarse_solver=:spai0)`.
  CPU uses `:hypre` by default and the legacy CUDA
  backend uses `:amgx`. An initialized Jutul preconditioner can also be passed.
- `smoother_type`: full-system smoother. The default is `:ilu0` on CPU and
  `:dilu` on accelerator KA backends. The `:ka_*` choices use the new
  backend-portable smoothers.
- `amg_arg`, `smoother_arg`, `cpr_arg`: keyword arguments forwarded to the
  pressure AMG, full-system smoother, and CPR constructors, respectively.
  PMIS requires a SPAI0 pressure smoother. Other KA pressure AMG methods
  default to Gauss-Seidel on CPU with one default-pool thread and SPAI0
  otherwise. `amg_arg.smoother_type` overrides those defaults.
- `cpr_type=nothing`: type of CPR (`:true_impes`, `:quasi_impes` or `nothing` for automatic)
- `partial_update=true`: perform partial update of CPR preconditioner outside of AMG update (see above)
- `rtol=1e-3`: relative tolerance for the linear solver
- `max_iterations=100`: limit for linear solver iterations

## Arguments relating to AMG reuse
- `update_interval=:ministep`: how often the full CPR pressure preconditioner
  gets updated (`:once`, `:iteration`, `:ministep`, or `:step`)
- `update_interval_partial=:iteration`: how often the partial CPR pressure
  update runs between full updates
- `amg_rebuild_tolerance=0.05`: a positive value downgrades a scheduled full
  update to a partial update when the relative 2-norm change in the pressure
  matrix's nonzero values since the last full update is at or below this
  tolerance (5% by default). The reference values are saved only after full
  updates. Set to zero to always perform scheduled full updates without
  checking matrix changes. This mode only applies to CSR pressure matrices
  (`Jutul.StaticSparsityMatrixCSR`) with non-HYPRE preconditioners; other
  configurations ignore the tolerance and do not save reference values.
- `update_type`: KA AMG reuse mode for full pressure updates. Defaults to
  `:partial_sparsity` when `amg_rebuild_tolerance` is zero and `:memory` when
  it is positive. An explicit value overrides this default.
- `update_type_partial=:operators`: KA AMG reuse mode for partial pressure
  updates. Both update paths fully refresh the AMG and system smoothers. HYPRE
  performs a full setup for either path. The pressure system itself is updated
  from the current Jacobian on every preconditioner update.

For `update_type` and `update_type_partial`, the available options are, in order
of increasing aggressiveness (lower cost, potentially higher iteration count):
- `:memory`: Reuse memory, but do full resetup of the AMG hierarchy.
- `:sparsity`: Reuse the sparsity pattern of the AMG hierarchy, but do full
  resetup of the operators (keeping coarse-fine splits)
- `:partial_sparsity`: Reuse the sparsity pattern for the finest levels, but do
  full resetup of the operators on the coarser levels.
- `:partial_operators`: Reuse the operators for the finest levels, but do full
  resetup of the operators on the coarser levels.
- `:operators`: Reuse the full AMG operators without any resetup. Smoothers and
  Galerkin products are recomputed.

Additional keywords are passed onto the linear solver constructor.
"""
function select_reservoir_linear_solver(model, precond = :cpr;
        backend = :auto,
        rtol = missing,
        atol = missing,
        v = 0,
        mode = :forward,
        solver = :bicgstab,
        max_iterations = missing,
        amg_rebuild_tolerance = 0.05,
        update_interval = :ministep,
        update_interval_partial = :iteration,
        update_type = ifelse(iszero(amg_rebuild_tolerance), :partial_sparsity, :memory),
        update_type_partial = :operators,
        partial_update = true,
        amg_type = missing,
        amg_arg = NamedTuple(),
        smoother_type = missing,
        smoother_arg = NamedTuple(),
        cpr_type = missing,
        cpr_arg = NamedTuple(),
        precond_side = missing,
        float_type = Float64,
        kwarg...
    )
    is_equation_major = !Jutul.is_cell_major(matrix_layout(model.context))
    is_ka_model_context = model.context isa Jutul.KernelAbstractionsContext
    is_ka_cpu = is_ka_model_context && Jutul.is_cpu_backend(model.context)
    if backend == :auto
        if is_ka_model_context && !is_equation_major
            backend = :ka
        else
            backend = :cpu
        end
    end
    is_ka_backend = backend == :ka
    backend in (:cpu, :cuda, :ka) || throw(ArgumentError(
        "Backend $backend not supported, must be :auto, :cpu, :ka or :cuda."))

    # A scalar reservoir Jacobian already represents the pressure system.
    is_cpr = precond in (:cpr, :cprw) && Jutul.model_block_size(model) > 1
    if is_ka_backend
        ka_backend = model.context.backend
        if is_ka_cpu
            array_type = "Julia"
        else
            bs = "$(typeof(ka_backend))"
            array_type = split(bs, "Backend")[1]
        end
        is_accelerator_ka = !is_ka_cpu
        !is_equation_major || throw(ArgumentError(
            "Equation-major storage is not supported for KernelAbstractions solvers. Set backend = :csr when setting up the model."))
        solver != :lu || throw(ArgumentError(
            "A direct LU solver is not supported for KernelAbstractions backends."))
        if ismissing(amg_type)
            amg_type = :pmis
        end
        krylov_constructor = GenericKrylov
        krylov_arg = NamedTuple()
    elseif backend == :cuda
        is_accelerator_ka = false
        array_type = "CUDA"
        # Check assumptions
        !is_equation_major || throw(ArgumentError("Equation-major storage not supported for CUDA backend. Set backend = :csr when setting up the model."))
        solver != :lu || throw(ArgumentError("LU direct solver not supported for CUDA backend."))
        has_cuda = !isnothing(Base.get_extension(JutulDarcy, :JutulDarcyCUDAExt))
        has_cuda || throw(ArgumentError("CUDA backend not available. You must run \"using CUDA\" before using this function."))
        has_amgx = !isnothing(Base.get_extension(JutulDarcy, :JutulDarcyAMGXExt))
        # Make sure that options are compatible with CUDA backend
        if is_cpr && !has_amgx
            jutul_message("AMGX", "AMGX not available, disabling CPR and falling back to ILU(0) preconditioner.")
            precond = :ilu0
        else
            amg_type = :amgx
        end
        if !ismissing(smoother_type) && smoother_type != :ilu0
            jutul_message("CUDA", "Smoother $smoother_type not supported for CUDA, falling back to ILU(0). Maybe you want :ka as the backend?")
            smoother_type = :ilu0
        end
        krylov_constructor = CUDAReservoirKrylov
        krylov_arg = (Float_t = float_type, )
    else
        array_type = "Julia"
        is_accelerator_ka = false
        if solver == :lu
            return LUSolver()
        end
        if is_equation_major
            return nothing
        end
        krylov_constructor = GenericKrylov
        krylov_arg = NamedTuple()
        @assert float_type == Float64 "Only Float64 supported for CPU backend."
        if ismissing(amg_type)
            amg_type = :hypre
        end
    end
    smoother = reservoir_system_smoother(smoother_type;
        backend = backend,
        array_type = array_type,
        smoother_arg...
    )

    if is_cpr
        if ismissing(cpr_type)
            if isa(model.system, ImmiscibleSystem)
                cpr_type = :analytical
            else
                cpr_type = :true_impes
            end
        end
        # Interactive/GC threads do not make the numerical worker pool parallel.
        is_serial = Threads.nthreads(:default) == 1
        if is_serial && is_ka_backend && is_ka_cpu && amg_type != :pmis
            default_pressure_smoother_type = :gauss_seidel
        else
            default_pressure_smoother_type = :spai0
        end

        if is_ka_backend && amg_type isa Symbol
            ka_amg_defaults = (
                smoother_type = default_pressure_smoother_type,
                reuse = update_type,
                reuse_partial = update_type_partial,
            )
            amg_arg = merge(ka_amg_defaults, (; pairs(amg_arg)...))
        end
        p_solve = reservoir_system_amg(amg_type; backend = backend, array_type = array_type, amg_arg...)
        if p_solve isa Jutul.AMGPreconditioner &&
                p_solve.options.coarsening isa Jutul.KAPreconditioners.PMIS &&
                !(p_solve.options.smoother isa Jutul.KAPreconditioners.SPAI0)
            throw(ArgumentError("PMIS requires a SPAI0 pressure smoother"))
        end
        prec = CPRPreconditioner(
            p_solve, smoother;
            strategy = cpr_type,
            variant = precond,
            update_interval = update_interval,
            partial_update = partial_update,
            amg_rebuild_tolerance = amg_rebuild_tolerance,
            update_interval_partial = update_interval_partial,
            mode = mode,
            cpr_arg...
        )
        default_tol = 0.005
        max_it = 50
    else
        default_tol = 0.01
        max_it = 200
        prec = smoother
    end
    if ismissing(rtol) || isnothing(rtol)
        rtol = default_tol
    end
    if ismissing(max_iterations)
        max_iterations = max_it
        if mode == :adjoint
            # No outer loop to control - add more iterations.
            max_iterations *= 4
        end
    end
    if ismissing(precond_side)
        if mode == :forward
            precond_side = :right
        else
            precond_side = :left
        end
    end
    lsolve = krylov_constructor(
        solver;
        verbose = v,
        preconditioner = prec,
        relative_tolerance = rtol,
        absolute_tolerance = atol,
        max_iterations = max_iterations,
        precond_side = precond_side,
        krylov_arg...,
        kwarg...
    )
    return lsolve
end

function reservoir_system_smoother(s::JutulPreconditioner; kwarg...)
    return s
end

function reservoir_system_smoother(s::AbstractString; kwarg...)
    if length(kwarg) > 0
        jutul_message("reservoir_system_smoother", "You passed a preconditioner and keyword arguments: $(keys(kwarg)), they will be ignored")
    end
    return reservoir_system_smoother(Symbol(s); kwarg...)
end

function reservoir_system_smoother(type::Union{Missing, Symbol}; backend = :cpu, array_type = "Julia", kwarg...)
    if !ismissing(type)
        type_string = String(type)
        if startswith(type_string, "ka_")
            method = Symbol(type_string[4:end])
            return Jutul.KASmootherPreconditioner(method; kwarg...)
        end
    end
    if backend == :cpu || backend == :cuda
        if ismissing(type) || type == :ilu0
            return ILUZeroPreconditioner(; kwarg...)
        elseif type == :jacobi
            return JacobiPreconditioner(; kwarg...)
        elseif type == :spai0
            return SPAI0Preconditioner(; kwarg...)
        else
            throw(ArgumentError("Unsupported reservoir smoother for backend $backend: $type"))
        end
    elseif backend == :ka
        if ismissing(type)
            type = :ilu0
        end
        return Jutul.KASmootherPreconditioner(type; kwarg...)
    else
        throw(ArgumentError("Unsupported backend for reservoir smoother: $backend, should be :ka, :cpu, or :cuda"))
    end
end

function reservoir_system_amg(s::JutulPreconditioner; kwarg...)
    if length(kwarg) > 0
        jutul_message("reservoir_system_amg", "You passed a preconditioner and keyword arguments: $(keys(kwarg)), they will be ignored")
    end
    return s
end

function reservoir_system_amg(s::AbstractString; kwarg...)
    return reservoir_system_amg(Symbol(s); kwarg...)
end

function reservoir_system_amg(variant = missing;
        amgcl_type = :amg,
        backend = :cpu,
        array_type = "Julia",
        kwarg...
    )
    is_defaulted = ismissing(variant)
    if backend == :cpu
        if is_defaulted || variant == :hypre
            amg = BoomerAMGPreconditioner(; kwarg...)
        elseif variant == :amgcl
            if length(kwarg) == 0
                # Some reasonable defaults for reservoir system
                agg = (
                    coarsening = (
                        type = "aggregation",
                        over_interp = 1.0,
                        aggr = (
                            eps_strong = 0.1,
                        )
                    ),
                    npre = 3,
                    npost = 3,
                    ncycle = 1,
                    coarse_enough = 1000,
                    pre_cycles = 1,
                    relax = (
                        type = "spai0",
                    ),
                )
                if amgcl_type == :amg
                    # Direct AMG as preconditioner
                    kwarg = agg
                elseif amgcl_type == :amg_solver
                    # Nexted Krylov solve - should use FGMRES on outside.
                    kwarg = (
                        solver = (
                            type = :fgmres,
                            tol = 1e-2,
                            verbose = false
                            ),
                        precond = agg,
                    )
                end
            end
            amg = Jutul.AMGCLPreconditioner(amgcl_type; kwarg...)
        end
    elseif backend == :ka
        # Jutul variants
        if ismissing(variant)
            variant = :hmis
        end
        amg = Jutul.AMGPreconditioner(variant;
            kwarg...
        )
    elseif backend == :cuda
        is_defaulted || variant == :amgx || throw(ArgumentError("CUDA backend only supports AMGX variant"))
        amg = AMGXPreconditioner(; kwarg...)
    else
        throw(ArgumentError("Unsupported backend: $backend"))
    end
    return amg
end

function select_reservoir_linear_solver(model::MultiModel, arg...; kwarg...)
    rmodel = reservoir_model(model)
    return select_reservoir_linear_solver(rmodel, arg...; kwarg...)
end

function Jutul.select_linear_solver(m::SimulationModel{<:Any, S, <:Any, <:Any}; kwarg...) where S<:MultiPhaseSystem
    return select_reservoir_linear_solver(m; kwarg...)
end

function Jutul.select_linear_solver_multimodel(model::MultiModel,
        rmodel::SimulationModel{<:Any, <:MultiPhaseSystem}; mode = :forward, kwarg...)
    if mode == :adjoint && supports_adjoint_cprw(model, rmodel)
        return select_reservoir_linear_solver(rmodel, :cprw; mode, kwarg...)
    end
    return Jutul.select_linear_solver(rmodel; mode, kwarg...)
end

function supports_adjoint_cprw(model, rmodel)
    model.reduction == :schur_apply || return false
    get(model.models, :Reservoir, nothing) === rmodel || return false
    rmodel.context isa Union{ParallelCSRContext, Jutul.KernelAbstractionsContext} || return false
    Jutul.is_cell_major(matrix_layout(rmodel.context)) || return false
    haskey(rmodel.equations, :tracers) && return false
    groups = model.groups
    groups isa AbstractVector || return false
    first(groups) == 1 && count(==(1), groups) == 1 && maximum(groups) == 2 || return false
    has_simple_well = false
    for submodel in values(model.models)
        if model_or_domain_is_well(submodel)
            physical_representation(submodel.domain) isa SimpleWell || return false
            has_simple_well = true
        end
    end
    return has_simple_well
end
