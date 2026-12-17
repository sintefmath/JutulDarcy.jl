using JutulDarcy: get_1d_reservoir, setup_well, setup_reservoir_model,
    setup_reservoir_state, setup_reservoir_forces, MultiPhaseCompositionalSystemLV,
    AqueousPhase, LiquidPhase, VaporPhase, InjectorControl, ProducerControl, TotalRateTarget,
    BottomHolePressureTarget
using JutulDarcy.MultiComponentFlash: GenericCubicEOS, MolecularProperty, MultiComponentMixture,
    SoreideWhitson, PengRobinson, PengRobinsonCorrected, SoaveRedlichKwong, RedlichKwong, ZudkevitchJoffe, KValuesEOS

const MODEL_GROUPS = (
    single_phase = ((:single_phase, false),),
    immiscible = ((:immiscible_2ph, false), (:immiscible_3ph, false)),
    blackoil = ((:bo_spe1, false), (:deck_spe1, false), (:deck_spe9, false)),
    olympus = ((:deck_olympus, false),),
    geothermal = ((:geothermal, true),),
    thermal = ((:deck_thermal, true),),
    ccs = ((:co2brine_immiscible, false), (:co2brine_immiscible, true),
           (:co2brine_kvalue, false), (:co2brine_kvalue, true)),
    gas_water = ((:gas_water, false), (:gas_water, true)),
    tracer = ((:deck_tracer, false), (:deck_thermal_tracer, true)),
)
const PRECOMPILE_CASES = tuple(Iterators.flatten(values(MODEL_GROUPS))...)
const COMPOSITIONAL_MODELS = (:compositional, :compositional_water,
    :thermal_compositional, :thermal_compositional_water)
const MODEL_NAMES = (keys(MODEL_GROUPS)..., COMPOSITIONAL_MODELS..., :smoothers)
const DEFAULT_CASES = ((:single_phase, false), (:immiscible_2ph, false), (:deck_spe1, false))

function precompile_plan(; full = false, models = :auto, eos = :auto, components = 3)
    selected = models === :auto ? (full ? MODEL_NAMES : (:compositional,)) : models
    equations = eos === :auto ? (full ? EOS_NAMES : (:pr,)) : eos
    cases = models === :auto && !full ? DEFAULT_CASES :
        tuple((case for name in selected if haskey(MODEL_GROUPS, name) for case in MODEL_GROUPS[name])...)
    compositions = [(; ncomponents, eos = equation,
            water = name in (:compositional_water, :thermal_compositional_water),
            thermal = name in (:thermal_compositional, :thermal_compositional_water))
        for name in selected if name in COMPOSITIONAL_MODELS
        for equation in equations for ncomponents in 2:components]
    return (; cases, compositions, olympus = :olympus in selected, smoothers = :smoothers in selected)
end

function precompile_case(physics, thermal; normalize_model = false, split_wells = false)
    if physics in (:immiscible_3ph, :co2brine_immiscible, :co2brine_kvalue, :gas_water)
        return precompile_storage_case(physics, thermal; normalize_model, split_wells)
    elseif physics in (:deck_spe1, :deck_spe9)
        name = physics == :deck_spe1 ? "SPE1" : "SPE9"
        deck = JutulDarcy.GeoEnergyIO.test_input_file_path(name, name * ".DATA")
    elseif physics == :deck_olympus
        deck = joinpath(pkgdir(JutulDarcy), "test", "data", "OLYMPUS_SMALL.DATA")
    elseif physics in (:deck_thermal, :deck_tracer, :deck_thermal_tracer)
        filename = physics == :deck_thermal ? "HEAT_SMALL.DATA" :
            physics == :deck_tracer ? "TRACER_SMALL.DATA" : "THERMAL_TRACER_SMALL.DATA"
        deck = joinpath(pkgdir(JutulDarcy), "test", "data", "thermal", filename)
    else
        return JutulDarcy.setup_mini_wellcase(physics; nstep = 1, total_time = 60.0, block_backend = true, normalize_model, split_wells)
    end
    return load_precompile_file(deck; normalize_model, split_wells)
end

function precompile_file_path(path)
    path isa AbstractString || throw(ArgumentError("Expected a precompile file path"))
    path = abspath(expanduser(path))
    lowercase(splitext(path)[2]) in (".data", ".afi", ".jl") ||
        throw(ArgumentError("Expected a DATA, AFI or Julia file, got $path"))
    isfile(path) || throw(ArgumentError("Precompile file does not exist: $path"))
    return path
end

function load_precompile_file(path; owner = JutulDarcy, split_wells = false, normalize_model = false)
    path = precompile_file_path(path)
    extension = lowercase(splitext(path)[2])
    if extension == ".jl"
        # Include while this child module is open. Mutating Main or a closed
        # module during package precompilation breaks incremental compilation.
        name = gensym(:JutulDarcyWarmup)
        scope = Core.eval(owner, :(module $name
            include($path)
        end))
        case = Base.invokelatest(script_case, scope, path)
        case isa JutulCase || throw(ArgumentError("$path must define case as a JutulCase"))
    else
        Base.include_dependency(path)
        case = redirect_stdio(; stdout = devnull, stderr = devnull) do
            load_case(path, extension; verbose = false, split_wells, normalize_model)
        end
    end
    return limit_case(case, 1)
end

function load_precompile_deck(deck; split_wells = false, normalize_model = false)
    # Keep case setup diagnostics quiet while letting failures reach the workload handler.
    return redirect_stdio(; stdout = devnull, stderr = devnull) do
        load_case(deck, ".data"; verbose = false, split_wells, normalize_model)
    end
end

function precompile_olympus_setup(; split_wells = false, strict = true, normalize_model = false)
    try
        deck = JutulDarcy.GeoEnergyIO.test_input_file_path("OLYMPUS_1", "OLYMPUS_1.DATA")
        return load_precompile_deck(deck; split_wells, normalize_model)
    catch err
        err isa InterruptException && rethrow()
        @warn "OLYMPUS_1 case setup precompile workload failed" split_wells exception = (err, catch_backtrace())
        strict && rethrow()
        return nothing
    end
end

const EOS_TYPES = (
    pr = PengRobinson, prcorr = PengRobinsonCorrected, srk = SoaveRedlichKwong,
    rk = RedlichKwong, zj = ZudkevitchJoffe,
)
const EOS_NAMES = (keys(EOS_TYPES)..., :kvalue)

function precompile_compositional_case(ncomponents; split_wells = false, normalize_model = false,
        eos = :pr, water = false, thermal = false)
    domain = get_1d_reservoir(4)
    wells = [setup_well(domain, [1]; name = :Injector),
        setup_well(domain, [4]; name = :Producer)]
    species = ("Methane", "n-Decane", "Ethane", "n-Propane", "n-Butane", "n-Pentane",
        "n-Hexane", "n-Heptane", "n-Octane", "n-Nonane", "n-Undecane", "n-Dodecane")
    properties = [MolecularProperty(species[mod1(i, length(species))]) for i in 1:ncomponents]
    mixture = MultiComponentMixture(properties)
    if eos == :kvalue
        equation = KValuesEOS([isodd(i) ? 5.0 : 0.05 for i in 1:ncomponents], mixture)
    else
        equation = GenericCubicEOS(mixture, EOS_TYPES[eos]())
    end
    phases = (LiquidPhase(), VaporPhase())
    densities = (750.0, 1.0)
    if water
        phases = (AqueousPhase(), phases...)
        densities = (1000.0, densities...)
    end
    system = MultiPhaseCompositionalSystemLV(equation, phases; reference_densities = densities)
    model, parameters = setup_reservoir_model(domain, system;
        wells, extra_out = true, block_backend = true, split_wells, normalize_model, thermal)
    saturation = water ? (; ImmiscibleSaturation = 0.2) : (;)
    state0 = setup_reservoir_state(model; Pressure = 8e6, Temperature = 320.0,
        OverallMoleFractions = fill(1 / ncomponents, ncomponents), saturation...)
    injection = zeros(ncomponents + water)
    injection[1] = 1.0
    controls = Dict(
        :Injector => InjectorControl(TotalRateTarget(1e-5), injection; density = 1.0, temperature = 320.0),
        :Producer => ProducerControl(BottomHolePressureTarget(7.95e6)),
    )
    forces = setup_reservoir_forces(model; control = controls)
    return JutulCase(model, [1.0], forces; state0, parameters)
end

function precompile_storage_case(physics, thermal; normalize_model = false, split_wells = false)
    domain = get_1d_reservoir(4)
    wells = [setup_well(domain, [1]; name = :Injector),
        setup_well(domain, [4]; name = :Producer)]
    if physics == :immiscible_3ph
        system = JutulDarcy.ImmiscibleSystem((AqueousPhase(), LiquidPhase(), VaporPhase());
            reference_densities = (1000.0, 750.0, 1.0))
        options = (;)
        composition = (Saturations = [0.2, 0.7, 0.1],)
        injection = [1.0, 0.0, 0.0]
    elseif physics == :gas_water
        mixture = MultiComponentMixture(["Water", "Methane", "CarbonDioxide"];
            names = ["H2O", "C1", "CO2"])
        eos = GenericCubicEOS(mixture, SoreideWhitson(mixture))
        system = MultiPhaseCompositionalSystemLV(eos, (LiquidPhase(), VaporPhase());
            reference_densities = (1000.0, 1.0))
        options = (;)
        composition = (OverallMoleFractions = [0.8, 0.15, 0.05],)
        injection = [0.0, 1.0, 0.0]
    else
        immiscible = physics == :co2brine_immiscible
        system = :co2brine
        options = (co2_physics = immiscible ? :immiscible : :kvalue, co2_source = :csp11)
        composition = immiscible ? (Saturations = [0.8, 0.2],) : (OverallMoleFractions = [0.8, 0.2],)
        injection = [0.0, 1.0]
    end
    model, parameters = setup_reservoir_model(domain, system;
        wells, extra_out = true, block_backend = true, thermal, normalize_model, split_wells, options...)
    state0 = setup_reservoir_state(model; Pressure = 1.5e7, Temperature = 325.0, composition...)
    controls = Dict(
        :Injector => InjectorControl(TotalRateTarget(1e-5), injection; density = 100.0, temperature = 320.0),
        :Producer => ProducerControl(BottomHolePressureTarget(1.49e7)),
    )
    forces = setup_reservoir_forces(model; control = controls)
    return JutulCase(model, [1.0], forces; state0, parameters)
end

function precompile_smoothers(::Val{N}, mode) where N
    # A block tridiagonal matrix exercises setup, reuse and application of the
    # full-system smoothers without compiling entire simulations for each one.
    gpu = mode in (:ka_cuda, :ka_amd)
    T = gpu ? Float32 : Float64
    diagonal = T(4) * one(Jutul.SMatrix{N, N, T})
    off_diagonal = -diagonal / T(4)
    A = Jutul.static_sparsity_sparse([1, 1, 2, 2, 2, 3, 3], [1, 2, 1, 2, 3, 2, 3],
        [diagonal, off_diagonal, off_diagonal, diagonal, off_diagonal, off_diagonal, diagonal])
    rhs = fill(one(T), 3 * N)
    if mode == :default
        context = ParallelCSRContext()
    else
        ka_backend = JutulDarcy.kernel_abstractions_backend(mode)
        context = Jutul.KernelAbstractionsContext(ka_backend; float_type = T, index_type = gpu ? Int32 : Int)
        A = Jutul.Adapt.adapt(context, A)
        rhs = Jutul.transfer(context, rhs)
    end
    backend = mode == :default ? :cpu : :ka
    array_type = mode == :ka_cuda ? "CUDA" : mode == :ka_amd ? "AMDGPU" : "Julia"
    residual = Jutul.unsafe_reinterpret(Jutul.SVector{N, T}, rhs, 3)
    output = similar(rhs)
    for name in (:ilu0, :ka_dilu, :spai0)
        smoother = JutulDarcy.reservoir_system_smoother(name; backend, array_type)
        Jutul.update_preconditioner!(smoother, A, residual, context, nothing)
        Jutul.update_preconditioner!(smoother, A, residual, context, nothing)
        Jutul.apply!(output, smoother, rhs)
    end
    return nothing
end

function precompile_simulations(mode, command; strict = true, full = false, components = 3,
        models = :auto, eos = :auto, files = String[], owner = JutulDarcy, normalize_model = false, run_case = nothing)
    plan = precompile_plan(; full, components, models, eos)
    split_wells = mode == :mpi
    options = (; split_wells, normalize_model)
    plan.olympus && precompile_olympus_setup(; strict, options...)
    function attempt(f, workload)
        try
            f()
        catch err
            (strict || err isa InterruptException) && rethrow()
            @warn "JutulDarcy precompilation failed" mode workload exception = (err, catch_backtrace())
        end
    end
    mktempdir() do dir
        args = parse_commandline(["case.jl", "--info-level", "-1", "--number-of-steps", "1"], command, mode)
        function simulate(case)
            if isnothing(run_case)
                run_simulation(case, dir, "case", mode, args)
            else
                run_case(case, dir, "case", args)
            end
        end
        for (physics, thermal) in plan.cases
            attempt((; physics, thermal)) do
                simulate(precompile_case(physics, thermal; options...))
            end
        end
        for composition in plan.compositions
            attempt(composition) do
                simulate(precompile_compositional_case(composition.ncomponents; options...,
                    eos = composition.eos, water = composition.water, thermal = composition.thermal))
            end
        end
        for path in files
            attempt(path) do
                case = load_precompile_file(path; owner, options...)
                Base.invokelatest(simulate, case)
            end
        end
        if plan.smoothers
            for n in 1:components
                attempt((; smoother_block = n)) do
                    precompile_smoothers(Val(n), split_wells ? :default : mode)
                end
            end
        end
    end
    return nothing
end
