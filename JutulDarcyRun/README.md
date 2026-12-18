# JutulDarcyRun

Install the CPU app from GitHub with Julia 1.12 or later.

```julia
using Pkg
Pkg.Apps.develop(url = "https://github.com/sintefmath/JutulDarcy.jl.git",
    subdir = "JutulDarcyRun/apps/hypre")
```

With Julia's app directory (usually `~/.julia/bin`) on your `PATH`, run
`jdrun-hypre field.DATA --output-path results` or `jdrun-hypre --help`.

To use an existing checkout, install from this directory and run the included example.

```sh
julia -e 'using Pkg; Pkg.Apps.develop(path = "apps/hypre")'
jdrun-hypre ../test/data/OLYMPUS_SMALL.DATA --output-path results
```

See the [user guide](../docs/src/man/advanced/compiled.md) for other backends,
standalone builds and precompile settings.

Based on [JutulDarcyRun.jl](https://github.com/sintefmath/JutulDarcyRun.jl).
The repository's [MIT license](../LICENSE) applies here.
