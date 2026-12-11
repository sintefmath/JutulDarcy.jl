# # Quasi- and Gauss-Newton solvers
# <tags: Blackoil, HistoryMatching, Differentiability>
# JutulDarcy supports two built-in types of solvers for optimzation problems.
# These solvers minimize some scalar objective function by leveraging gradients
# of the objective with respect to the model parameters. Quasi-Newton solvers
# like LBFGS rely on taking the gradient of the objective to approximate the
# Hessian, while Gauss-Newton solvers 
using Jutul, JutulDarcy, GeoEnergyIO, GLMakie
data_pth = joinpath(GeoEnergyIO.test_input_file_path("SPE1"), "SPE1.DATA")
data = parse_data_file(data_pth);
case = setup_case_from_data_file(data);
opt_problem = setup_reservoir_dict_optimization(case, use_multipliers = true)
free_optimization_parameter!(opt_problem, "parameters.multiplier_pore_volume", abs_min = 0.1, abs_max = 10.0)
# ## Create a new truth case by perturbing the base case
# We create quite a simple modified case by setting a global pore-volume
# multiplier. The resulting optimization problem still has one multiplier per
# cell unless we perform lumping to tell the solver that parameters are
# correlated.
prm_truth = deepcopy(opt_problem.parameters)
prm_truth[:parameters][:multiplier_pore_volume] .= 4.3

case_truth = opt_problem.setup_function(prm_truth)
result_truth = simulate_reservoir(case_truth)
result_base = simulate_reservoir(case)
# ## Define two objectives: One for least squares and one for scalar mismatch
import JutulDarcy.HistoryMatching: match_well!, history_match_objective, match_injectors!, match_producers!
obj_qn = history_match_objective(case, result_truth)
obj_gn = history_match_objective(case, result_truth, least_squares = true)

for obj in [obj_qn, obj_gn]
    match_injectors!(obj, :bhp)
    match_producers!(obj, :bhp)
    match_producers!(obj, :grat)
    display(obj)
end

# ## Run Quasi-Newton optimizer
# This is the default optimizer.
opt_problem_qn = deepcopy(opt_problem)
prm_qn = optimize_reservoir(opt_problem_qn, obj_qn)
# ## Run the Gauss-Newton
# We solve this as a nonlinear least squares problem. This will use a
# Levenberg-Marquardt solver.
opt_problem_gn = deepcopy(opt_problem)
prm_gn = optimize_reservoir(opt_problem_gn, obj_gn, least_squares = true)
# ## Plot the convergence
# Note that the mismatch objectives are slightly different between the two
# solvers. We can still compare them to see that the Gauss-Newton solver
# converges much more quickly.
fig = Figure()
ax = Axis(fig[1, 1], yscale = log10, xlabel = "Iteration", ylabel = "Residual")
scatter!(ax, opt_problem_qn.history.objectives, label = "Quasi-Newton")
scatter!(ax, opt_problem_gn.history.objectives, label = "Gauss-Newton")
axislegend()
fig
# ## Show the multipliers for the different models
using Statistics
prm = Dict(
    "Gauss-Newton" => prm_gn,
    "Quasi-Newton" => prm_qn,
    "Base case" => opt_problem.parameters,
    "Truth case" => prm_truth,
)
for (k, v) in pairs(prm)
    mval = mean(v[:parameters][:multiplier_pore_volume])
    println("$k: Mean multiplier $mval")
end
# ## Solve and plot the matched models
# Both solvers recover the observations. We also plot the field pressure and gas
# in place, as these are hidden responses impacted by pore-volume that the
# solver does not have access to.
function solve_matched(x)
    c = opt_problem.setup_function(x)
    return simulate_reservoir(c)
end

result_qn = solve_matched(prm_qn)
result_gn = solve_matched(prm_qn)

results = Dict(
    "Truth" => result_truth,
    "Gauss-Newton" => result_gn,
    "Quasi-Newton" => result_qn,
    "Base case" => result_base
)

plot_summary(results,
    plots = ["INJ:WBHP", "PROD:WBHP", "PROD:WGPR", "PROD:WLPR", "FPRP", "FGIP"],
    cols = 2
)
