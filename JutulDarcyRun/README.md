# JutulDarcyRun

Run the included example with Julia 1.12 or later from this directory.

```sh
julia --project=apps/hypre -e 'using Pkg; Pkg.instantiate()'
julia --project=apps/hypre -m JutulDarcyRunHYPRE ../test/data/OLYMPUS_SMALL.DATA --output-path results
```

See the [user guide](../docs/src/man/advanced/compiled.md) for other backends,
standalone builds and precompile settings.

Based on [JutulDarcyRun.jl](https://github.com/sintefmath/JutulDarcyRun.jl).
The repository's [MIT license](../LICENSE) applies here.
