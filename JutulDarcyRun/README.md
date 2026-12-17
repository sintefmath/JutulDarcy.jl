# JutulDarcyRun

The runner is part of JutulDarcy. It accepts Eclipse DATA files, AFI files and
Julia scripts that define a top-level `case::JutulCase`. Only run trusted Julia
scripts. They execute in the current process.

From a Julia environment containing JutulDarcy, run one report step with

```julia
using JutulDarcy.JutulDarcyRun: run_cli
run_cli(["CASE.DATA", "--number-of-steps", "1", "--csv"], "jdrun", :default)
```

Use `:ka` for KernelAbstractions on CPU. The output directory defaults to
`CASE_jutul_output`. It contains the live DBG log, EGRID, UNRST, SMSPEC and
UNSMRY files. Use `--output-path` to change it, `--vtk` for ParaView files
and `--output-substates` for internal timesteps on serial backends.
The runner replaces matching output files and the CSV directory on success.

## Precompilation

To warm up all built-in model families on both CPU backends, run

```julia
using JutulDarcy
set_precompile(mode = :both, full = true, components = 5, models = :auto, eos = :auto)
```

Restart Julia after changing settings. Full coverage can take a long time.
To focus on specific families and equations of state, use

```julia
set_precompile(mode = :ka, gpu = true, components = 4,
    models = [:ccs, :geothermal, :compositional, :compositional_water],
    eos = [:pr, :srk])
```

CPU modes are `:default`, `:ka`, `:both` and `:none`. Set `gpu=true` for CUDA
and AMDGPU workloads when the corresponding extension loads with a functional
device. Set `mpi=true` to enable the single-rank MPI workload. These switches
are independent of CPU mode and do not install backend packages.

| Model selection | Workload |
| --- | --- |
| `:single_phase`, `:immiscible` | Single-phase, two-phase and three-phase flow |
| `:blackoil`, `:olympus` | Miniature black-oil, SPE1, SPE9 and OLYMPUS cases |
| `:ccs` | Immiscible and K-value CO₂–brine, isothermal and thermal |
| `:gas_water` | Søreide–Whitson gas–water, isothermal and thermal |
| `:geothermal`, `:thermal`, `:tracer` | Geothermal, thermal deck, isothermal and thermal tracers |
| `:compositional`, `:compositional_water` | Liquid and vapor with optional immiscible water |
| `:thermal_compositional`, `:thermal_compositional_water` | The same phase choices with energy conservation |
| `:smoothers` | ILU0, DILU and SPAI0 for block sizes 1 through `components` |

Each selected compositional family runs with 2 through `components` EOS
components. Immiscible water is additional. Choose `:pr` (Peng–Robinson),
`:prcorr` (corrected Peng–Robinson), `:srk` (Soave–Redlich–Kwong),
`:rk` (Redlich–Kwong), `:zj` (Zudkevitch–Joffe) or `:kvalue` (constant
K-values). CCS and gas–water cases use their own fluid models.

With `models=:auto` and `eos=:auto`, the default workload covers single-phase,
two-phase immiscible, SPE1 and Peng–Robinson without water. `full=true`
expands both automatic selections to all choices. Explicit lists replace
the respective automatic selections.

### Warm up your own cases

```julia
set_precompile(files = ["field.DATA", "model.afi", "custom.jl"])
```

Paths are resolved when you call the helper. Each enabled backend runs
the first report step in temporary output storage. Use `models=[]` to run
only the files or `files=[]` to clear the list. A failed case produces a
warning identifying the workload and backend.

**Only add trusted Julia files.** Precompilation executes them automatically.
Each script runs in its own module and must define a top-level `case`.
Use `@__DIR__` for relative inputs. Script code controls its own model options
and may have side effects. A minimal example is

```julia
using JutulDarcy
case = JutulDarcy.setup_mini_wellcase(:immiscible_2ph; nstep = 1)
```

### Sharing settings with launchers

When the checkout or one of its five `jdrun-*` projects is active,
`set_precompile` writes the changed settings to all six local projects.
Use `launchers=false` to update just the active project. From another
environment, use `launchers=true` to also update the local checkout and
launchers. Standalone builds inherit their launcher’s preferences.
These choices affect compilation only. Each launcher still runs its own backend.

Omitted settings are unchanged. To restore the defaults, run

```julia
set_precompile(mode = :default, gpu = false, mpi = false, components = 3,
    full = false, models = :auto, eos = :auto, files = [], normalize_model = false)
```

## Optional model normalization

Pass `normalize_model = true` to `setup_reservoir_model`,
`setup_case_from_data_file`, `setup_case_from_afi` or `setup_case_from_mrst`,
or use `--normalize-model` with DATA and AFI inputs. For `simulate_data_file`,
use `setup_arg = (; normalize_model = true)`.

The reservoir then has a `StaticFluidVolume` parameter and a `FluidVolume`
secondary variable. Multiphase models also have `CapillaryPressure`. Missing
laws use zero rock compressibility and zero capillary pressure. Supplied laws
take precedence. The DATA option `normalize` still controls mole fractions.
The precompilation preference only selects the model used for warmup.

## Launchers and standalone builds

The launchers use Julia 1.12 or later and point to the local checkout.
From this directory, substitute `hypre`, `cuda`, `amdgpu` or `mpi` for `ka`
to select another launcher.

```sh
julia --project=apps/ka -e 'using Pkg; Pkg.instantiate()'
julia --project=apps/ka -m JutulDarcyRunKA --help
julia --project=apps/ka -m JutulDarcyRunKA CASE.DATA --csv
```

For a standalone bundle, instantiate the build environment and supply any
optional warmup cases. Each is run for one step in a separate Julia process.

```sh
julia --project=executables -e 'using Pkg; Pkg.instantiate()'
julia --project=executables executables/ka/build.jl CASE.DATA
```

The default bundle directory is `executables/ka/build/jdrun-ka`. Pass
`--output-path` to select another unused directory.

Adapted from [JutulDarcyRun.jl](https://github.com/sintefmath/JutulDarcyRun.jl/tree/d4e6c6f5e7e49c5c5bef5cbf4b71c4b231147291)
under the [MIT license](../src/JutulDarcyRun/LICENSE).
