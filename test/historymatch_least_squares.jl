using Jutul, JutulDarcy, Test, ForwardDiff
using JutulDarcy.HistoryMatching

@testset "Local least-squares history matching" begin
    case = JutulDarcy.setup_mini_wellcase(:immiscible_2ph; nstep = 2, total_time = 6.0)
    model, forces = case.model, case.forces
    fmodel = model[:Facility]
    injector = JutulDarcy.get_well_position(fmodel.domain, :Injector)
    producer = JutulDarcy.get_well_position(fmodel.domain, :Producer)
    x = zeros(4)
    x[injector], x[producer] = 200.0, 100.0
    x[2 + injector], x[2 + producer] = 2.0, -3.0
    function state_from_values(x)
        return JutulStorage(Dict(:Facility => (
            BottomHolePressure = x[1:2],
            TotalSurfaceMassRate = 1000 .* x[3:4],
            SurfacePhaseRates = vcat(zeros(eltype(x), 1, 2), reshape(x[3:4], 1, 2))
        )))
    end
    state = state_from_values(x)
    step_info = Dict(:step => 1, :time => 2.0, :dt => 2.0, :substep_global => 1)
    times = [0.0, 6.0]
    obj = history_match_objective(case; least_squares = true, scale = 3.0)
    @test obj isa LocalLeastSquaresHistoryMatchObjective
    @test Jutul.adjoint_wrap_objective(obj, model) === obj
    @test !Jutul.objective_depends_on_parameters(obj)
    @test occursin("LocalLeastSquaresHistoryMatchObjective", sprint(show, obj))

    @test obj(model, state, 2.0, step_info, forces) == Float64[]
    @test Jutul.evaluate_objective(obj, model, [state, state], [2.0, 3.0], forces) == Float64[]
    hm = HistoryMatching.HistoryMatch(case)
    @test history_match_objective(hm; least_squares = true) isa LocalLeastSquaresHistoryMatchObjective
    @test LocalLeastSquaresHistoryMatchObjective(hm).evaluation_count[] == 0
    @test history_match_objective(hm) isa HistoryMatching.GlobalHistoryMatchObjective
    @test history_match_objective(case) isa HistoryMatching.SumHistoryMatchObjective
    @test_throws ArgumentError history_match_objective(case; least_squares = true, is_global = true)
    @test_throws "does not support periods" history_match_objective(case; least_squares = true, periods = [3.0])

    # Integrated residuals use sqrt(total_scale/total_time) normalization.
    # The exponent must not turn an unsquared residual into a higher power.
    match_injectors!(obj, :bhp; data = [210.0, 210.0], t = times,
        weight = [2.0, 0.5], scale = 0.25, exponent = 3.0)
    count = obj.evaluation_count[]
    @test obj(model, state, 2.0, step_info, forces) ≈ [30.0]/sqrt(18.0)
    @test obj.evaluation_count[] == count + 1

    # Register rate before BHP: output order stays grouped by quantity. Producer
    # rates are reported as positive production, even though state rates are negative.
    match_producers!(obj, :rate; data = [2.5, 2.5], t = times, weight = 3.0, scale = 0.1)
    HistoryMatching.match_well!(obj, :Producer, :bhp; is_injector = false,
        data = [95.0, 95.0], t = times, scale = 0.2)
    expected = [30.0, 6.0, 0.9]/sqrt(18.0)
    @test obj(model, state, 2.0, step_info, forces) ≈ expected
    @test Jutul.evaluate_objective(obj, model, [state, state], [2.0, 3.0], forces) ≈ [41.25, 15.0, 2.25]/sqrt(18.0)
    @test_throws "Cumulative well matches are not supported for LocalLeastSquaresHistoryMatchObjective." match_producers!(obj, :cumulative_oil)
    @test_throws "Weight vector length must match" match_injectors!(obj, :bhp; data = [210.0, 210.0], t = times, weight = [1.0])

    @testset "Multiple matches of one quantity" begin
        repeated = history_match_objective(case; least_squares = true, scale = 1.0)
        match_producers!(repeated, :bhp; data = [90.0, 90.0], t = times, scale = 1.0)
        match_producers!(repeated, :bhp; data = [110.0, 110.0], t = times, scale = 2.0)
        @test repeated(model, state, 2.0, step_info, forces) ≈ [20.0, 40.0]/sqrt(6.0)
    end

    @testset "Automatic differentiation" begin
        residuals = x -> obj(model, state_from_values(x), 2.0, step_info, forces)
        jac = ForwardDiff.jacobian(residuals, x)
        reference = zeros(3, 4)
        reference[1, injector] = -3.0
        reference[2, producer] = 1.2
        reference[3, 2 + producer] = -1.8
        @test jac ≈ reference/sqrt(18.0)
        @test all(isfinite, jac)
    end

    @testset "Logging and scalar objective regression" begin
        obj.match.logger.data = Dict{Symbol, Any}()
        @test obj(model, state, 2.0, step_info, forces) ≈ expected
        log = obj.match.logger.data
        @test length(log[:Injector]) == 1
        @test length(log[:Producer]) == 2
        @test only(log[:Injector]).value ≈ 10.0
        @test [entry.value for entry in log[:Producer]] ≈ [2.0, 0.3]
        obj.match.logger.data = missing
        scalar = HistoryMatching.SumHistoryMatchObjective(obj.match, Ref(0))
        # The injector match uses exponent 3; other scalar matches remain squared.
        @test scalar(model, state, 2.0, step_info, forces) ≈ 3 * 2 * (5.0^3 + 1.0^2 + 0.15^2)
    end

    @testset "Missing observations keep vector entries" begin
        masked = history_match_objective(case; least_squares = true)
        match_injectors!(masked, :bhp; data = [NaN, NaN], t = times, scale = 1.0)
        match_producers!(masked, :bhp; data = [0.0, 0.0], t = times, scale = 1.0)
        match_producers!(masked, :rate; data = [1.0, 1.0], t = times, weight = 0.0)
        @test masked(model, state, 2.0, step_info, forces) == zeros(3)
        @test ForwardDiff.jacobian(x -> masked(model, state_from_values(x), 2.0, step_info, forces), x) == zeros(3, 4)
    end

    @testset "Reservoir result evaluation" begin
        result = simulate_reservoir(case; info_level = -1, output_substates = true)
        observed = history_match_objective(case, result; least_squares = true, scale = 1.0)
        match_injectors!(observed, :bhp; scale = 1.0)
        @test evaluate_match(observed, result) isa Vector
        @test evaluate_match(observed, result) ≈ [0.0] atol = 1.0e-7
        match_producers!(observed, :orat; scale = 1.0)
        value, log = evaluate_match(observed, result; log = true)
        @test value isa Vector
        @test value ≈ zeros(2) atol = 1.0e-7
        @test Set(keys(log)) == Set((:Injector, :Producer))
        @test ismissing(observed.match.logger.data)
    end
end
