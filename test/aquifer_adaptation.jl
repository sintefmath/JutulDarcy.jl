using Test, Jutul, JutulDarcy, Adapt
using JutulDarcy: Aquifers
using JutulDarcy.StaticArrays: SArray
using Jutul.KernelExecution: KernelAbstractions

# A portable kernel adaptor catches retained host arrays and metadata even
# when the CI worker has no GPU.
struct AquiferKernelTestAdaptor end
Adapt.adapt_storage(::AquiferKernelTestAdaptor, x::Array) = SArray{Tuple{size(x)...}}(x)

function aquifer_adaptation_model()
    domain = reservoir_domain(CartesianMesh((2, 1, 1), (200.0, 100.0, 10.0));
        porosity = 0.2, permeability = 1e-12)
    aquifers = [
        setup_aquifer([1, 2]; name = :CarterTracy, initial_pressure = 11e6,
            datum_depth = 5.0, permeability = 1e-12, porosity = 0.2,
            compressibility = 1e-9, inner_radius = 10.0, thickness = 10.0,
            weights = [1, 3], influence_table = [0.0 1.0; 1.0 1.5; 2.0 1.75]),
        setup_aquifer([2]; type = :fetkovich, name = :Fetkovich,
            initial_pressure = 12e6, datum_depth = 5.0, initial_water_volume = 1e5,
            compressibility = 1e-8, productivity_index = 1e-10),
        setup_aquifer([1, 2]; type = :constant_flux, name = :Flux,
            water_flux = 2e-5, weights = [2.0, 3.0])
    ]
    system = ImmiscibleSystem((AqueousPhase(),); reference_densities = [1000.0])
    return setup_reservoir_model(domain, system; aquifers, block_backend = false)
end

function test_aquifer_adaptation(context, kernel_convert)
    original = aquifer_adaptation_model()
    adapted = Adapt.adapt(context, original)
    for key in (:CarterTracy, :Fetkovich, :Flux)
        host = original[key]
        model = adapted[key]
        @test model.domain.name == key
        @test Array(model.domain.cells) == host.domain.cells
        @test Array(model.domain.weights) == host.domain.weights
        @test model.domain.gravity === host.domain.gravity
        @test model.system.parameters === host.system.parameters
        @test model.domain.system.parameters === host.domain.system.parameters
        # Numerical metadata retains its original precision.
        @test all(x -> x isa Float64, model.system.parameters)
        kernel_model = kernel_convert(model)
        @test kernel_model.domain.name === nothing
        @test isbitstype(typeof(kernel_model))
        @test isbitstype(typeof(kernel_convert(model.domain)))
    end
    influence = adapted[:CarterTracy].system.influence
    host_influence = original[:CarterTracy].system.influence
    @test Array(influence.X) == host_influence.X
    @test Array(influence.F) == host_influence.F
    @test isbitstype(typeof(kernel_convert(adapted[:CarterTracy].system)))
    for (host, pair) in zip(original.cross_terms, adapted.cross_terms)
        ct = pair.cross_term
        @test Array(ct.cells) == host.cross_term.cells
        @test Array(ct.weights) == host.cross_term.weights
        @test Array(ct.depths) == host.cross_term.depths
        @test ct.gravity === host.cross_term.gravity
        @test ct.water_phase == host.cross_term.water_phase
        @test ct.water_component == host.cross_term.water_component
        @test isbitstype(typeof(kernel_convert(ct)))
    end
    return adapted
end

@testset "Aquifer structural adaptation" begin
    context = KernelAbstractionsContext(KernelAbstractions.CPU())
    model = test_aquifer_adaptation(context, x -> Adapt.adapt(AquiferKernelTestAdaptor(), x))
    for key in (:CarterTracy, :Fetkovich, :Flux)
        domain = Adapt.adapt(AquiferKernelTestAdaptor(), model[key].domain)
        @test domain.cells isa SArray
        @test domain.weights isa SArray
        @test domain.name === nothing
    end
    system = Adapt.adapt(AquiferKernelTestAdaptor(), model[:CarterTracy].system)
    @test system.influence.X isa SArray
    @test system.influence.F isa SArray
    @test system.influence(0.5) ≈ 1.25
end
