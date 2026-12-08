##############################
#             API            #
##############################

"""
    history_match_objective(case::JutulCase)
    history_match_objective(case::JutulCase, res::ReservoirSimResult)
    history_match_objective(case::JutulCase, states, summary_to_match_against)

Set up a history match objective. The history match objective computes the
mismatch between simulation results and observed data for a given case. The
objective can be either global or sum, depending on the `is_global` keyword
argument. Sum is generally faster to compute, but may be more sensitive to sharp
gradients. Cumulative matches are only available for the global option.

Set `least_squares = true` to create a [`LocalLeastSquaresHistoryMatchObjective`](@ref).
It returns a vector of signed, unsquared misfits instead of a scalar sum. Each
requested well/quantity has its own entry, including when there is only one
match. Time normalization makes its squared norm agree with the quadratic
scalar objective for constant weighted misfits. The signed residuals are
summed over time, so errors of opposite sign can cancel; no absolute-value kinks
are introduced before aggregation.
`least_squares = true` cannot be combined with `is_global = true`.

For scalar objectives, the mismatch is written as (for each matched well):

    `f(x) = sum_i w_i * (sim_i(x) - obs_i)^n` (n defaults to 2)

where `w_i` is a weight for the i-th well match, `sim_i(x)` is the simulated
value for the i-th step well match, and `obs_i` is the observed value for the
i-th well match. The sum is taken over all well matches in the history match
object. You must first instantiate a history match object with
`history_match_objective`, and then add well matches with `match_injectors!` and
`match_producers!` where you can also set weights per step.
"""
function history_match_objective(case::JutulCase, states_or_reservoir_result = missing, summary = missing;
        is_global::Bool = false,
        least_squares::Bool = false,
        kwarg...
    )
    # The matching type is the same for both global and sum objectives, but the
    # objective type itself is different.
    if ismissing(summary) && !ismissing(states_or_reservoir_result)
        if haskey(states_or_reservoir_result, "VALUES")
            summary, states_or_reservoir_result = states_or_reservoir_result, summary
        end
    end
    hm = HistoryMatch(case, states_or_reservoir_result, summary; kwarg...)
    return history_match_objective(hm; is_global = is_global, least_squares = least_squares)
end

function history_match_objective(case::JutulCase, res::JutulDarcy.ReservoirSimResult; kwarg...)
    return history_match_objective(case, res.states, res.summary; kwarg...)
end

function history_match_objective(hm::HistoryMatch;
        least_squares::Bool = false,
        is_global::Bool = !least_squares
    )
    counter = Ref(0)
    if least_squares
        is_global && throw(ArgumentError("Local least-squares history matching does not support is_global = true."))
        return LocalLeastSquaresHistoryMatchObjective(hm)
    elseif is_global
        return GlobalHistoryMatchObjective(hm, counter)
    else
        ismissing(hm.periods) || error("SumHistoryMatchObjective does not support periods.")
        return SumHistoryMatchObjective(hm, counter)
    end
end

function evaluate_match(obj::HistoryMatchObjective, result::ReservoirSimResult; log = false)
    hm = obj.match
    c = hm.case
    if log
        hm.logger.data = Dict{Symbol, Any}()
    else
        hm.logger.data = missing
    end
    obj = Jutul.evaluate_objective(obj, c, result.result)
    if log
        out = (obj, hm.logger.data)
        hm.logger.data = missing
    else
        out = obj
    end
    return out
end

"""
    match_well!(hm_obj, well_name, quantity; is_injector = true)
    match_well!(hm_obj, "WellName", "WBHP"; weight = 3.0, is_injector = true)

Add a well match to the history match object `hm_obj` for the well with name
`well_name` and quantity `quantity`. Additional keyword arguments:

- `weight`: Weighting factor for the well match. Can be a scalar or a vector
  with length equal to the number of report steps in the simulation case.
  Default is `1.0`. If you are matching multiple wells and quantities
  (especially rates and pressures), you may want to adjust the weights to
  balance the contributions to the overall objective.
- `is_injector`: Set to `true` if the well is an injector, `false` if it is a
  producer. Mandatory. Use [`match_injectors!`](@ref) or
  [`match_producers!`](@ref) for convenience.
- `data`: Optionally provide observation data as a vector with values per report
  step or a function (`t -> value_at_t`). If missing, data is taken from the
  case summary embedded in the history matching object.
- `scale`: Optionally provide a scaling factor for the well match. If missing, a
  default scale is used based on the quantity and phase to make the value
  roughly dimensionless.
- `exponent`: Exponent for the mismatch calculation. Default is `2.0` (squared
  difference). Ignored by `LocalLeastSquaresHistoryMatchObjective`, which always
  returns signed, unsquared misfits.
"""
function match_well!(hm::HistoryMatch, name::Union{String, Symbol}, quantity::Union{String, Symbol};
        weight::Union{Float64, Vector{Float64}} = 1.0,
        is_injector::Bool,
        data = missing,
        t = missing,
        scale = missing,
        is_sum_objective::Bool = false,
        is_least_squares::Bool = false,
        exponent::Float64 = 2.0
    )
    exponent > 0.0 || error("Exponent must be positive.")
    is_cumulative = false
    rmodel = reservoir_model(hm.case)
    sys = rmodel.system
    rhows = phase_reference_density(sys, JutulDarcy.AqueousPhase())
    rhoos = phase_reference_density(sys, JutulDarcy.LiquidPhase())
    rhogs = phase_reference_density(sys, JutulDarcy.VaporPhase())
    rhols = 0.5*(rhoos + rhows)

    # Rates
    t_scale = 1.0/(si_unit(:day))
    grat_scale = t_scale*rhogs
    orat_scale = t_scale*rhoos
    wrat_scale = t_scale*rhows
    lrat_scale = t_scale*rhols
    # grat_scale = wrat_scale = orat_scale = lrat_scale = 1.0
    bhp_scale = t_scale/(10*si_unit(:bar))
    # Cumulative production
    gtotal_scale = rhogs
    ototal_scale = rhoos
    wtotal_scale = rhows
    ltotal_scale = rhols

    if is_injector
        if quantity isa Symbol
            if quantity == :rate
                quantity = "RATE"
            elseif quantity == :grat
                quantity = "WGIR"
            elseif quantity == :orat
                quantity = "WOIR"
            elseif quantity == :wrat
                quantity = "WWIR"
            elseif quantity == :bhp
                quantity = "WBHP"
            else
                error("Unsupported quantity '$quantity' for injector well match.")
            end
        end
        quantity = uppercase(quantity)
        if quantity == "RATE"
            dest = hm.injector_rate
            dscale = lrat_scale
        elseif quantity == "WGIR"
            dest = hm.injector_grat
            dscale = grat_scale
        elseif quantity == "WOIR"
            dest = hm.injector_orat
            dscale = orat_scale
        elseif quantity == "WWIR"
            dest = hm.injector_wrat
            dscale = wrat_scale
        elseif quantity == "WBHP"
            dest = hm.injector_bhp
            dscale = bhp_scale
        else
            error("Unsupported quantity '$quantity' for injector well match.")
        end
    else
        if quantity isa Symbol
            if quantity == :rate
                quantity = "RATE"
            elseif quantity == :bhp
                quantity = "WBHP"
            elseif quantity == :wrat
                quantity = "WWPR"
            elseif quantity == :grat
                quantity = "WGPR"
            elseif quantity == :orat
                quantity = "WOPR"
            elseif quantity == :lrat
                quantity = "WLPR"
            elseif quantity == :cumulative_oil
                quantity = "WOPT"
            elseif quantity == :cumulative_gas
                quantity = "WGPT"
            elseif quantity == :cumulative_water
                quantity = "WWPT"
            elseif quantity == :cumulative_liquid
                quantity = "WLPT"
            elseif quantity == :wcut
                quantity = "WWCT"
            elseif quantity == :gor
                quantity = "WGOR"
            elseif quantity == :wgr
                quantity = "WWGR"
            elseif quantity == :glr
                quantity = "WGLR"
            else
                error("Unsupported quantity '$quantity' for producer well match.")
            end
        end
        quantity = uppercase(quantity)
        if quantity == "RATE"
            dest = hm.producer_rate
            dscale = lrat_scale
        elseif quantity == "WBHP"
            dest = hm.producer_bhp
            dscale = bhp_scale
        elseif quantity == "WGPR"
            dest = hm.producer_grat
            dscale = grat_scale
        elseif quantity == "WOPR"
            dest = hm.producer_orat
            dscale = orat_scale
        elseif quantity == "WLPR"
            dest = hm.producer_lrat
            dscale = lrat_scale
        elseif quantity == "WWPR"
            dest = hm.producer_wrat
            dscale = wrat_scale
        elseif quantity == "WOPT"
            dest = hm.producer_cumulative_oil
            is_cumulative = true
            dscale = gtotal_scale
        elseif quantity == "WGPT"
            dest = hm.producer_cumulative_gas
            is_cumulative = true
            dscale = ototal_scale
        elseif quantity == "WWPT"
            dest = hm.producer_cumulative_water
            is_cumulative = true
            dscale = wtotal_scale
        elseif quantity == "WLPT"
            dest = hm.producer_cumulative_liquid
            is_cumulative = true
            dscale = ltotal_scale
        elseif quantity == "WWCT"
            dest = hm.producer_water_cut
            dscale = t_scale
        elseif quantity == "WGOR"
            dest = hm.producer_gas_oil_ratio
            dscale = t_scale*1e-6
        elseif quantity == "WWGR"
            dest = hm.producer_water_gas_ratio
            dscale = t_scale
        elseif quantity == "WGLR"
            dest = hm.producer_gas_liquid_ratio
            dscale = t_scale*1e-6
        else
            error("Unsupported quantity '$quantity' for producer well match.")
        end
    end
    if is_least_squares && is_cumulative
        error("Cumulative well matches are not supported for LocalLeastSquaresHistoryMatchObjective.")
    elseif is_sum_objective && is_cumulative
        error("Cumulative well matches are not supported for SumHistoryMatchObjective.")
    end
    data = get_well_data(hm, name, quantity, data, t)
    if weight isa Vector
        length(weight) == length(hm.case.dt) || error("Weight vector length must match number of simulation report steps in case ($(length(hm.case.dt))).")
    end
    if ismissing(scale)
        scale = dscale
    end
    wm = WellMatch(Symbol(name), quantity, weight, scale, is_injector, data, exponent)
    # total rates can be computed from other rates...
    push!(dest, wm)
    return hm
end

function phase_reference_density(sys, phase)
    if phase in JutulDarcy.get_phases(sys)
        idx = JutulDarcy.phase_index(sys, phase)
        rhos = JutulDarcy.reference_densities(sys)
        val = rhos[idx]
    else
        val = 1000.0
    end
    return val
end

"""
    match_injectors!(obj, "WBHP", weight = 3.0)

Match a quantity for all injectors in the history match object `obj`. See
[`match_well!`](@ref) for details on the keyword arguments.

# Possible quantities for injectors:
- `:bhp` or `"WBHP"`: Bottom hole pressure
- `:rate` or `"RATE"`: Total volumetric injection rate at standard conditions
- `:orat` or `"WOIR"`: Oil volumetric injection rate at standard conditions
- `:wrat` or `"WWIR"`: Water volumetric injection rate at standard conditions
- `:grat` or `"WGIR"`: Gas volumetric injection rate at standard conditions
"""
function match_injectors!(hm::HistoryMatch, quantity::Union{String, Symbol}, wells = get_injectors(hm); kwarg...)
    if wells isa Symbol || wells isa String
        wells = [wells]
    end
    for w in wells
        match_well!(hm, w, quantity; is_injector = true, kwarg...)
    end
    return hm
end

"""
    match_producers!(obj, "ORAT", weight = 3.0)
Match a quantity for all producers in the history match object `obj`. See
[`match_well!`](@ref) for details on the keyword arguments.

# Possible quantities for producers:
- `:bhp` or `"WBHP"`: Bottom hole pressure
- `:rate` or `"RATE"`: Total volumetric production rate at standard conditions
- `:orat` or `"WOPR"`: Oil volumetric production rate at standard conditions
- `:wrat` or `"WWPR"`: Water volumetric production rate at standard conditions
- `:grat` or `"WGPR"`: Gas volumetric production rate at standard conditions
- `:lrat` or `"WLPR"`: Liquid volumetric production rate at standard conditions
- `:wcut` or `"WWCT"`: Water cut (ratio of water to total liquid production)
- `:gor` or `"WGOR"`: Gas-oil ratio (ratio of gas to oil production)
- `:wgr` or `"WWGR"`: Water-gas ratio (ratio of water to gas production)
- `:glr` or `"WGLR"`: Gas-liquid ratio (ratio of gas to liquid production)
- `:cumulative_oil` or `"WOPT"`: Cumulative oil production at standard conditions (requires global objective)
- `:cumulative_gas` or `"WGPT"`: Cumulative gas production at standard conditions (requires global objective)
- `:cumulative_water` or `"WWPT"`: Cumulative water production at standard conditions (requires global objective)
- `:cumulative_liquid` or `"WLPT"`: Cumulative liquid production at standard conditions (requires global objective)
"""
function match_producers!(hm::HistoryMatch, quantity::Union{String, Symbol}, wells = get_producers(hm); kwarg...)
    if wells isa Symbol || wells isa String
        wells = [wells]
    end
    for w in wells
        match_well!(hm, w, quantity; is_injector = false, kwarg...)
    end
    return hm
end

function match_injectors!(obj::HistoryMatchObjective, arg...; kwarg...)
    return match_injectors!(obj.match, arg...; kwarg...,
        is_sum_objective = obj isa SumHistoryMatchObjective,
        is_least_squares = obj isa LocalLeastSquaresHistoryMatchObjective)
end

function match_producers!(obj::HistoryMatchObjective, arg...; kwarg...)
    return match_producers!(obj.match, arg...; kwarg...,
        is_sum_objective = obj isa SumHistoryMatchObjective,
        is_least_squares = obj isa LocalLeastSquaresHistoryMatchObjective)
end

function match_well!(obj::HistoryMatchObjective, arg...; kwarg...)
    return match_well!(obj.match, arg...; kwarg...,
        is_sum_objective = obj isa SumHistoryMatchObjective,
        is_least_squares = obj isa LocalLeastSquaresHistoryMatchObjective)
end
