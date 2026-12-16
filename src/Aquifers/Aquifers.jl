module Aquifers

using Jutul
using LinearAlgebra: norm
import ForwardDiff
import Adapt
import ..JutulDarcy
import ..JutulDarcy: AqueousPhase, LiquidPhase, CompositionalSystem, get_phases,
    component_names, has_other_phase, reference_densities, gravity_constant,
    phase_pressure, reservoir_domain, select_injector_mixture_spec,
    FlowBoundaryCondition, DEFAULT_MINIMUM_PRESSURE

export setup_aquifer

include("types.jl")
include("adapt.jl")
include("constructors.jl")
include("parameters.jl")
include("equations.jl")
include("cross_terms.jl")
include("numerical.jl")
include("deck.jl")

end
