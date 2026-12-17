"""
Run DATA, AFI or Julia cases with a selected simulator backend. The Julia apps
and standalone executables both call `run_cli`. [`set_precompile`](@ref) selects
which simulations to warm up when Julia builds the package cache or a bundle.

```julia
using JutulDarcy.JutulDarcyRun: run_cli
run_cli(["CASE.DATA", "--number-of-steps", "1", "--csv"], "jdrun", :default)
```
"""
module JutulDarcyRun

using ArgParse
using ..StandardOutput: write_summary_csv
using FileWatching.Pidfile: mkpidlock
using Jutul: Cells, JacobiPreconditioner, JutulCase, MultiModel, ParallelCSRContext,
    degrees_of_freedom_per_entity, is_cell_major,
    jutul_message, matrix_layout, si_unit
using Jutul: export_mesh_vtu, physical_representation
using JutulDarcy: setup_case_from_afi, setup_case_from_data_file, simulate_reservoir,
    write_standard_output
import Jutul
import JutulDarcy

include("cli.jl")
include("logging.jl")
include("simulation.jl")
include("output.jl")
include("precompile.jl")

end
