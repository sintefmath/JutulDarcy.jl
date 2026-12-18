# Precompilation, apps and executables

- **Julia scripts and notebooks** — Precompile a small case if you often run
  similar simulations in fresh Julia sessions.
- **Command line** — Use an app to run a deck without writing a Julia script.
- **Machines without Julia** — Build a standalone simulator and distribute the bundle.

## Precompile a case in Julia

Choose a small deck with the same physics as your larger runs. In your Julia
project, replace `field.DATA` with the path to that deck.

```julia
using JutulDarcy
set_precompile(files = ["field.DATA"])
```

Restart Julia and load JutulDarcy again. Julia runs the first report step
of the deck alongside the built-in examples. This makes precompilation slower but can
speed up the first simulation in each new session.

## Choose the default simulation mode

Use `JutulDarcy.set_default_mode` to remember a solver for the active Julia project.
The change applies immediately.

```julia
using JutulDarcy
JutulDarcy.set_default_mode(:ka)         # KernelAbstractions on CPU
simulate_reservoir(case)                 # Uses :ka
simulate_reservoir(case; mode = :default) # Override for one run
JutulDarcy.set_default_mode(:default)    # Restore the standard solver
```

Use `set_precompile(mode = :ka)` separately to warm up that solver.
Command-line apps select their own backend.

## Run a deck from the command line

### Install from GitHub

With Julia 1.12 or later, install the CPU app directly from the repository URL.

```julia
using Pkg
Pkg.Apps.develop(url = "https://github.com/sintefmath/JutulDarcy.jl.git",
    subdir = "JutulDarcyRun/apps/hypre")
```

`Pkg.Apps.develop` keeps the whole repository so the app can load JutulDarcy
and JutulDarcyRun from the same checkout. Add Julia's app directory
(`~/.julia/bin` by default) to your shell's `PATH` if needed. Then run

```sh
jdrun-hypre --help
jdrun-hypre field.DATA --output-path results
```

Replace `field.DATA` with your DATA, AFI or Julia file. The log, grid, restart
and summary files go in `results/`. Use `--vtk` for ParaView or `--csv` for
summary tables. Reruns overwrite matching files only. Use a fresh output
directory to keep tables from different runs separate.

To install another backend, use its subdirectory in the same Julia command.
Each app has its own shell command.

| Backend | Repository subdirectory | Installed command |
| --- | --- | --- |
| Standard CPU solver | `JutulDarcyRun/apps/hypre` | `jdrun-hypre` |
| KernelAbstractions on CPU | `JutulDarcyRun/apps/ka` | `jdrun-ka` |
| NVIDIA GPU | `JutulDarcyRun/apps/cuda` | `jdrun-cuda` |
| AMD GPU | `JutulDarcyRun/apps/amdgpu` | `jdrun-amdgpu` |
| Distributed simulation | `JutulDarcyRun/apps/mpi` | `jdrun-mpi` |

### Install from a local checkout

To edit the code or try the bundled example, clone the repository and install
the app from its directory. Keep the checkout in place while using the app.

```sh
git clone https://github.com/sintefmath/JutulDarcy.jl.git
cd JutulDarcy.jl
julia -e 'using Pkg; Pkg.Apps.develop(path = "JutulDarcyRun/apps/hypre")'
jdrun-hypre test/data/OLYMPUS_SMALL.DATA --output-path results
```

## Standalone reservoir simulator

Start at the root of the local checkout above. Install the build dependencies
and use PackageCompiler to build the CPU app. After the backend name, pass
zero or more space-separated paths to DATA, AFI or Julia cases. The build
runs the first report step of each case.

```sh
cd JutulDarcyRun
julia --project=executables -e 'using Pkg; Pkg.instantiate()'
julia --project=executables executables/build.jl hypre ../test/data/OLYMPUS_SMALL.DATA
executables/hypre/build/jdrun-hypre/bin/jdrun-hypre ../test/data/OLYMPUS_SMALL.DATA --output-path results-standalone
```

Copy the entire `executables/hypre/build/jdrun-hypre/` directory to a compatible
machine. Use `--cpu-target generic` when building for different CPUs. Check GPU
driver and MPI compatibility if applicable. Rebuild after changing code or
preferences, using `--output-path` to select a fresh build directory.

## Fine-tune precompilation

The defaults cover single-phase flow, two-phase immiscible flow, SPE1 and
Peng–Robinson mixtures. To target a seven-component mixture with water on
the KernelAbstractions CPU backend, use

```julia
set_precompile(mode = :ka, models = [:compositional_water], components = [7], eos = :pr)
```

Water is an additional phase. Use `[3, 7]` for two sizes or `1:7` for a range.
Omitted options keep their values. Use `files=[]` to drop a previous deck.

For a shared installation, `full=true` with `models=:auto, eos=:auto` covers
all families and equations of state. Each combination adds compilation time.

### Interactive plots

If you often inspect results in Julia, run `set_precompile(gui=true)`.
Restart Julia and load JutulDarcy and your usual Makie backend. The Makie
extension uses a small two-step simulation to precompile `plot_reservoir`,
`plot_summary`, `plot_well_results` and `plot_reservoir_measurables` without
opening a window. This increases build time and cache size, so leave it off
for batch runs. It defaults to `false` and is independent of `mode` and `full`.

### Built-in models

| `models` | Cases |
| --- | --- |
| `:single_phase`, `:immiscible` | Single-phase, two- and three-phase flow |
| `:blackoil`, `:olympus` | Black-oil examples including SPE1, SPE9 and OLYMPUS |
| `:co2brine`, `:gas_water` | CO₂–brine and Søreide–Whitson gas–water, with and without heat transport |
| `:geothermal`, `:thermal`, `:tracer` | Geothermal, thermal deck and tracer cases |
| `:compositional`, `:compositional_water` | Liquid and vapor, optionally with immiscible water |
| `:thermal_compositional`, `:thermal_compositional_water` | The same mixtures with energy conservation |
| `:smoothers` | ILU0, DILU and SPAI0 |

Choose one EOS or a list such as `eos=[:pr, :srk]`. Options are Peng–Robinson
(`:pr`), corrected Peng–Robinson (`:prcorr`), Soave–Redlich–Kwong (`:srk`),
Redlich–Kwong (`:rk`), Zudkevitch–Joffe (`:zj`) and constant K-values (`:kvalue`).

### Use your own files

To skip built-in cases and precompile only your files, use

```julia
set_precompile(models = [], files = ["field.DATA", "model.afi", "custom.jl"])
```

Only use trusted Julia scripts. They run automatically in separate modules
and must assign a top-level `case = ...` of type `JutulCase`. Keep large inputs
in ordinary variables. Constants and typed globals can persist in the cache.

For normalized models, pass `normalize_model=true` to both `set_precompile`
and model setup. The equivalent app flag for DATA and AFI is `--normalize-model`.
It adds zero compressibility and zero capillary pressure only where missing.

### Restore the defaults

Run this and restart Julia.

```julia
set_precompile(mode = :default, gpu = false, mpi = false, gui = false, full = false,
    models = :auto, eos = :auto, components = 1:3, files = [], normalize_model = false)
```

### Keyword reference

```@docs
JutulDarcy.set_default_mode
set_precompile
```
