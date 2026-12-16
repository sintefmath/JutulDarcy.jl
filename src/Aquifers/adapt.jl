Adapt.@adapt_structure CarterTracyAquifer
Adapt.@adapt_structure FetkovichAquifer
Adapt.@adapt_structure ConstantFluxAquifer
Adapt.@adapt_structure AquiferCrossTerm

function adapt_aquifer_domain(to, domain, name)
    return AquiferDomain(
        name,
        Adapt.adapt(to, domain.system),
        Adapt.adapt(to, domain.cells),
        Adapt.adapt(to, domain.weights),
        Adapt.adapt(to, domain.gravity)
    )
end

# Keep the name for host-side model setup, but omit this metadata when the
# backend converts the model to a kernel argument (as for well domains).
Adapt.adapt_structure(ctx::KernelAbstractionsContext, domain::AquiferDomain) =
    adapt_aquifer_domain(ctx, domain, domain.name)
Adapt.adapt_structure(to, domain::AquiferDomain) =
    adapt_aquifer_domain(to, domain, nothing)
