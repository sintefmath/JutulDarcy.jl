"""
Run DATA, AFI or Julia cases with a selected simulator backend. The Julia apps
and standalone executables both call `run_cli`. [`set_precompile`](@ref) selects
which simulations to warm up when Julia builds the package cache or a bundle.

```julia
using JutulDarcyRun: run_cli
run_cli(["CASE.DATA", "--number-of-steps", "1", "--csv"], "jdrun", :default)
```
"""
module JutulDarcyRun

using ArgParse
using JutulDarcy.StandardOutput: write_summary_csv
using FileWatching.Pidfile: mkpidlock
using Jutul: Cells, JacobiPreconditioner, JutulCase, MultiModel, ParallelCSRContext,
    degrees_of_freedom_per_entity, is_cell_major,
    jutul_message, matrix_layout, si_unit
using Jutul: export_mesh_vtu, physical_representation
using JutulDarcy: simulate_reservoir, write_standard_output
using JutulDarcy.PrecompileWorkloads: limit_case, load_case
import Jutul
import JutulDarcy

include("cli.jl")
include("logging.jl")
include("simulation.jl")
include("output.jl")

function warmup_case(case, dir, mode)
    args = parse_commandline(["case.jl", "--info-level", "-1", "--number-of-steps", "1"], "jdrun", mode)
    if mode == :mpi
        return warmup_mpi_case(case, dir, args)
    end
    return run_simulation(case, dir, "case", mode, args)
end

function warmup_mpi_case end

end
