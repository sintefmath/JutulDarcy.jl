# Precompilation, apps and executables

| Choose | When you want to | What you need at run time |
| --- | --- | --- |
| Package precompilation | Reduce first-run compilation in Julia scripts and notebooks | Julia and your project |
| A Julia app | Run a case from the command line with a fixed backend | Julia and the app environment |
| A standalone executable | Distribute a simulator to another machine | The complete platform-specific bundle |

The CLI and standalone builds live in the separate `JutulDarcyRun/` package.
Using JutulDarcy by itself needs no launcher setup. Package warmups call
`simulate_reservoir` directly. Executable builds use the same model selections
and also exercise the runner's solver options and output writers.
Julia may still compile code when a simulation uses a different combination.

## Package precompilation

Use [`set_precompile`](@ref) in the project where you run simulations. Restart
Julia and load JutulDarcy again to rebuild the cache with the selected workloads.
Omitted settings keep their previous values. When the active project is the
JutulDarcy checkout, JutulDarcyRun or one of its apps, changes also apply to the other apps
and future standalone builds. Use `launchers=false` to update only the active project.

```julia
using JutulDarcy
set_precompile(mode = :both, components = [3, 7], eos = [:pr, :srk],
    models = [:compositional, :compositional_water, :smoothers])
```

This warms up three- and seven-component fluids with and without immiscible
water, plus smoother blocks of sizes three and seven. Use `components=1:7`
for the whole range or `components=[7]` for seven alone. A scalar `7` still means `1:7`. Water adds a phase
without changing the EOS component count. Decks and fixed models retain their
own component counts.

`mode=:default` selects the standard CPU solver and `:ka` selects
KernelAbstractions on CPU. These choices control warmup only. Select the
backend for each simulation separately. GPU and MPI warmups require their
respective extensions. GPU warmup needs a functional device and MPI uses one rank.

The default warms up single-phase, two-phase immiscible, SPE1 and Peng–Robinson
cases. With automatic selections, `full=true` covers every family and EOS below.
The cost grows with each combination of component count, EOS, model and backend.

| Selection | Cases |
| --- | --- |
| `:single_phase`, `:immiscible` | Single-phase, two- and three-phase flow |
| `:blackoil`, `:olympus` | Miniature black-oil, SPE1, SPE9 and OLYMPUS |
| `:ccs`, `:gas_water` | Immiscible and K-value CO₂–brine, Søreide–Whitson gas–water, each with and without heat transport |
| `:geothermal`, `:thermal`, `:tracer` | Geothermal, thermal deck and tracer cases |
| `:compositional`, `:compositional_water` | Liquid and vapor, optionally with immiscible water |
| `:thermal_compositional`, `:thermal_compositional_water` | The same choices with energy conservation |
| `:smoothers` | ILU0, DILU and SPAI0 |

The compositional EOS choices are Peng–Robinson (`:pr`), corrected Peng–Robinson
(`:prcorr`), Soave–Redlich–Kwong (`:srk`), Redlich–Kwong (`:rk`),
Zudkevitch–Joffe (`:zj`) and constant K-values (`:kvalue`).

To warm up just your own files, use `set_precompile(models=[], files=["field.DATA",
"model.afi", "custom.jl"])`. Each enabled backend runs the first report step in
temporary storage. **Only use trusted scripts.** A Julia file executes automatically
in its own module, must assign a top-level `case = ...` of type `JutulCase`, and can
have side effects. Keep large inputs in ordinary variables so warmup can release
them. Constants and explicitly typed globals can persist in the package cache.

```@docs
set_precompile
```

## Julia apps

Use Julia 1.12 or later and start in the checkout's `JutulDarcyRun` directory.
For example, run the KernelAbstractions app on CPU with

```sh
julia --project=apps/ka -e 'using Pkg; Pkg.instantiate()'
julia --project=apps/ka -m JutulDarcyRunKA CASE.DATA --csv
```

The other app directories are `hypre`, `cuda`, `amdgpu` and `mpi`, with modules
`JutulDarcyRunHYPRE`, `JutulDarcyRunCUDA`, `JutulDarcyRunAMDGPU` and
`JutulDarcyRunMPI`. Each app selects its backend independently of the warmup settings.

Apps and standalone executables accept the same arguments. Use `--help` for
solver and output options. By default, `CASE_jutul_output` holds the DBG log and
Eclipse grid, restart and summary files. `--vtk` adds ParaView output. A successful
run replaces matching output files and, with `--csv`, the CSV directory.

Use `--normalize-model` on DATA or AFI input to supply missing zero-compressibility
and zero-capillary laws. Existing laws are preserved. In Julia, pass
`normalize_model=true` to model or case setup. The DATA option `normalize`
separately controls mole fractions.

## Standalone reservoir simulator

From the same directory, use PackageCompiler to bundle an app with Julia and
its libraries. The build traces the launcher's workloads. Optional case paths
on the build command line add one-step runs in separate Julia processes.
A failed workload stops the build. Automatic package precompilation warns and
continues when a workload fails.

```sh
julia --project=executables -e 'using Pkg; Pkg.instantiate()'
julia --project=executables executables/ka/build.jl CASE.DATA
executables/ka/build/jdrun-ka/bin/jdrun-ka CASE.DATA --csv
```

Distribute the entire bundle to machines with a compatible platform and CPU.
GPU drivers and cluster MPI libraries must also be compatible. Rebuild after
changing code or warmup preferences. Use `--output-path` to choose an unused
destination for the new build.
