# Jutul's explorer dispatches on the backend's Screen type. Use its CPU
# buffers while compiling without a display backend.
module HeadlessBackend
    const Screen = Nothing
end

function precompile_gui()
    case = JutulDarcy.setup_mini_wellcase(:immiscible_2ph; dims = (3, 2, 2),
        nstep = 2, total_time = 120.0)
    result = simulate_reservoir(case; mode = :default, info_level = -1, error_on_incomplete = true)
    backend = Makie.current_backend()
    figure = Makie.current_figure()
    try
        plot_summary(result)
        plot_summary(result.summary)
        plot_well_results(result)
        plot_reservoir_measurables(case, result)
        if ismissing(backend)
            Makie.set_active_backend!(HeadlessBackend)
        end
        # The interactive viewer normally warns when GLMakie is inactive.
        Base.CoreLogging.with_logger(Base.CoreLogging.NullLogger()) do
            plot_reservoir(case, result; force_glmakie = false)
        end
    finally
        Makie.current_figure!(figure)
        Makie.set_active_backend!(backend)
    end
    return nothing
end

using PrecompileTools: @compile_workload
@compile_workload begin
    try
        JutulDarcy.check_precompile_warnings(precompile_gui)
    catch err
        (JutulDarcy.strict_precompile() || err isa InterruptException) && rethrow()
        @warn "JutulDarcy GUI precompilation failed" exception = (err, catch_backtrace())
    end
end
