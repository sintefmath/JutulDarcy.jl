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

```julia
using JutulDarcy
set_precompile(mode = :both, gpu = true, components = 5)
```

Restart Julia to pick up changes. Settings are local to the active project.
Omitted options retain their previous values. To restore the defaults, run

```julia
set_precompile(mode = :default, gpu = false, mpi = false,
    components = 3, full = false, normalize_model = false)
```

CPU modes are `:default`, `:ka`, `:both` and `:none`. GPU and MPI workloads
run independently in the corresponding package extensions. GPU workloads need
a functional CUDA or AMDGPU device during precompilation. MPI workloads use
one rank. No device package is installed by this setting.

The small workload covers single-phase, immiscible, SPE1 and compositional
cases from two through `components`. Set `components = 1` to skip that range.
Use `full = true` for the additional storage, geothermal, thermal, tracer,
SPE9, OLYMPUS and block smoother workloads. This can take considerably longer.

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
