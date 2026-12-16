abstract type AbstractAnalyticalAquifer <: JutulSystem end
abstract type PressureDrivenAquifer <: AbstractAnalyticalAquifer end

struct CarterTracyAquifer{P, I} <: PressureDrivenAquifer
    parameters::P
    influence::I
end

struct FetkovichAquifer{P} <: PressureDrivenAquifer
    parameters::P
end

struct ConstantFluxAquifer{P} <: AbstractAnalyticalAquifer
    parameters::P
end

struct AquiferDomain{A, I, W, G} <: JutulDomain
    name::Symbol
    system::A
    cells::I
    weights::W
    gravity::G
end

"""
Signed cumulative surface water volume transferred to the reservoir in m³.
"""
struct CumulativeWaterFlow <: ScalarVariable end
struct AquiferWaterBalance <: JutulEquation end
struct AquiferParameter <: ScalarVariable end

struct AquiferCrossTerm{C, W, D, R} <: Jutul.AdditiveCrossTerm
    cells::C
    weights::W
    depths::D
    gravity::R
    water_phase::Int
    water_component::Int
end
