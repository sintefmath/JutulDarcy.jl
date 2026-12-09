using Jutul, JutulDarcy, GeoEnergyIO, GLMakie
data_pth = joinpath(GeoEnergyIO.test_input_file_path("SPE1"), "SPE1.DATA")
data = parse_data_file(data_pth);
case = setup_case_from_data_file(data);

opt_problem = setup_reservoir_dict_optimization(case, use_multipliers = true)

free_optimization_parameter!(opt_problem, "parameters.multiplier_pore_volume", abs_min = 0.1, abs_max = 10.0)
free_optimization_parameter!(opt_problem, "parameters.multiplier_permeability", abs_min = 0.1, abs_max = 10.0)

prm = opt_problem.parameters

prm_truth = deepcopy(opt_problem.parameters)
prm_truth[:parameters][:multiplier_pore_volume] .= 4.3
prm_truth[:parameters][:multiplier_permeability] .= 0.3

case_truth = opt_problem.setup_function(prm_truth)
result_truth = simulate_reservoir(case_truth)
result_base = simulate_reservoir(case)
##
import JutulDarcy.HistoryMatching: match_well!, history_match_objective, match_injectors!, match_producers!
obj_qn = history_match_objective(case, result_truth)
obj_gn = history_match_objective(case, result_truth, least_squares = true)

for obj in [obj_qn, obj_gn]
    match_injectors!(obj, :bhp)
    match_producers!(obj, :bhp)
    match_producers!(obj, :grat)
    display(obj)
end

##
opt_problem_qn = deepcopy(opt_problem)
prm_qn = optimize_reservoir(opt_problem_qn, obj_qn)
##
opt_problem_gn = deepcopy(opt_problem)
prm_gn = optimize_reservoir(opt_problem_gn, obj_gn, least_squares = true)
##
fig = Figure()
ax = Axis(fig[1, 1], yscale = log10, xlabel = "Iteration", ylabel = "Residual")
scatter!(ax, opt_problem_qn.history.objectives, label = "Quasi-Newton")
scatter!(ax, opt_problem_gn.history.objectives, label = "Gauss-Newton")
axislegend()
fig

##
function solve_matched(x)
    c = opt_problem.setup_function(x)
    return simulate_reservoir(c)
end

result_qn  = solve_matched(prm_qn)
result_gn = solve_matched(prm_qn)
##
results = Dict(
    "Truth" => result_truth,
    "Gauss-Newton" => result_gn,
    "Quasi-Newton" => result_qn,
    "Base case" => result_base
)

plot_summary(results,
    plots = ["INJ:WBHP", "PROD:WBHP", "PROD:WGPR", "PROD:WLPR"],
    cols = 2
)