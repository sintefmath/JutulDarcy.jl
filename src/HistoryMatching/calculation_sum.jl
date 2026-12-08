function (local_obj::Union{SumHistoryMatchObjective, LocalLeastSquaresHistoryMatchObjective})(model, state, dt, step_info, forces)
    local_obj.evaluation_count[] += 1
    hm = local_obj.match
    ctrls = forces[:Facility].control
    fmodel = model[:Facility]
    fstate = state[:Facility]

    least_squares = local_obj isa LocalLeastSquaresHistoryMatchObjective
    val = get_step_mismatch_contributions(hm, fmodel, fstate, ctrls, step_info; least_squares)
    # Squaring the integrated residual should retain the scalar objective's
    # time scaling, independently of how the simulation splits its timesteps.
    scale = least_squares ? sqrt(hm.total_scale/sum(hm.case.dt)) : hm.total_scale
    return val*scale
end


function get_step_mismatch_contributions(hm, fmodel, fstate, ctrls, step_info; least_squares = false)
    val = 0.0
    function eval_match(x, sgn, target)
        return weighted_mismatch_for_step(hm.logger, x, fmodel, fstate, ctrls, sgn, Val(target), step_info; least_squares)
    end
    inj_sgn = 1.0
    prod_sgn = -1.0
    no_sgn = 1.0
    val = 0.0
    # Injectors
    bhp_inj = eval_match(hm.injector_bhp, 1.0, BottomHolePressureTarget(1.0))
    rate_inj = eval_match(hm.injector_rate, inj_sgn, TotalRateTarget(1.0))
    orat_inj = eval_match(hm.injector_orat, inj_sgn, SurfaceOilRateTarget(1.0))
    wrat_inj = eval_match(hm.injector_wrat, inj_sgn, SurfaceWaterRateTarget(1.0))
    grat_inj = eval_match(hm.injector_grat, inj_sgn, SurfaceGasRateTarget(1.0))
    # Producers
    bhp_prod = eval_match(hm.producer_bhp, 1.0, BottomHolePressureTarget(1.0))
    rate_prod = eval_match(hm.producer_rate, prod_sgn, TotalRateTarget(-1.0))
    grat_prod = eval_match(hm.producer_grat, prod_sgn, SurfaceGasRateTarget(-1.0))
    orat_prod = eval_match(hm.producer_orat, prod_sgn, SurfaceOilRateTarget(-1.0))
    lrat_prod = eval_match(hm.producer_lrat, prod_sgn, SurfaceLiquidRateTarget(-1.0))
    wrat_prod = eval_match(hm.producer_wrat, prod_sgn, SurfaceWaterRateTarget(-1.0))

    wcut_prod = eval_match(hm.producer_water_cut, no_sgn, JutulDarcy.WaterCutTarget(-1.0))
    gor_prod = eval_match(hm.producer_gas_oil_ratio, no_sgn, JutulDarcy.GasOilRatioTarget(-1.0))
    wgr_prod = eval_match(hm.producer_water_gas_ratio, no_sgn, JutulDarcy.WaterGasRatioTarget(-1.0))
    glr_prod = eval_match(hm.producer_gas_liquid_ratio, no_sgn, JutulDarcy.GasLiquidRatioTarget(-1.0))

    if least_squares
        return vcat(bhp_inj, rate_inj, orat_inj, wrat_inj, grat_inj,
            bhp_prod, rate_prod, grat_prod, orat_prod, lrat_prod, wrat_prod,
            wcut_prod, gor_prod, wgr_prod, glr_prod)
    end

    pressures = bhp_inj + bhp_prod
    inj_rates = rate_inj + orat_inj + wrat_inj + grat_inj
    prod_rates = rate_prod + grat_prod + orat_prod + lrat_prod + wrat_prod
    fractions = wcut_prod + gor_prod + wgr_prod + glr_prod

    if false
        println("Well match contributions: ")
        println(" BHP inj: $bhp_inj, rate inj: $rate_inj, orat inj: $orat_inj, wrat inj: $wrat_inj, grat inj: $grat_inj | ")
        println(" BHP prod: $bhp_prod, rate prod: $rate_prod, grat prod: $grat_prod, orat prod: $orat_prod, lrat prod: $lrat_prod, wrat prod: $wrat_prod ")
        println(" wcut prod: $wcut_prod, gor prod: $gor_prod, wgr prod: $wgr_prod, glr prod: $glr_prod ")
    end
    val = pressures + inj_rates + prod_rates + fractions
    return val

end

function weighted_mismatch_for_step(logger, matches::Vector{WellMatch}, fmodel, fstate, ctrls, sgn, target::Val, step_info;
        least_squares = false
    )
    if least_squares
        isempty(matches) && return Float64[]
        return map(wm -> weighted_mismatch_for_step(logger, wm, fmodel, fstate, ctrls, sgn, target, step_info; least_squares), matches)
    end
    out = 0.0
    for wm in matches
        out += weighted_mismatch_for_step(logger, wm, fmodel, fstate, ctrls, sgn, target, step_info)
    end
    return out
end

function weighted_mismatch_for_step(logger, wm::WellMatch, fmodel, fstate, ctrls, sgn, ::Val{target}, step_info;
        least_squares = false
    ) where target
    wname = wm.name
    val, obs, w_for_step = mismatch_for_step(fmodel, fstate, ctrls[wname], sgn, wm, target, step_info, missing)
    dt = step_info[:dt]
    delta = abs(val - obs)
    mismatch = least_squares ? delta : delta^wm.exponent
    added_value = dt*w_for_step*mismatch
    if !ismissing(logger.data)
        start = stop = step_info[:substep_global]
        if !haskey(logger.data, wname)
            logger.data[wname] = []
        end
        tsym = JutulDarcy.translate_target_to_symbol(target)
        push!(logger.data[wname], (start = start, stop = stop, target = tsym, value = added_value, is_cumulative = false, dt = dt, w = w_for_step))
    end
    return added_value
end
