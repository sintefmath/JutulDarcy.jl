abstract type AbstractFacilitySystem <: JutulSystem end

struct FacilitySystem{T} <: AbstractFacilitySystem
    multiphase::T
end

get_phases(sys::FacilitySystem) = get_phases(sys.multiphase)

abstract type SurfaceFacilityDomain <: JutulDomain end
abstract type WellControllerDomain <: SurfaceFacilityDomain end

const FacilityModel = SimulationModel{<:SurfaceFacilityDomain, <:AbstractFacilitySystem, <:Any, <:Any}

mutable struct WellGroup <: WellControllerDomain
    const well_symbols::Vector{Symbol} # Controlled wells
    "Can temporarily shut producers that try to reach zero rate multiple solves in a row"
    can_shut_producers::Bool
    "Can temporarily shut injectors that try to reach zero rate multiple solves in a row"
    can_shut_injectors::Bool
    well_to_group::Dict{Symbol, Symbol}
    group_to_wells::Dict{Symbol, Vector{Symbol}}
    group_to_well_numbers::Dict{Symbol, Vector{Int}}
    use_potentials::Dict{Symbol, Bool}
end

"""
    WellGroup(wells::Vector{Symbol}; groups = Dict(), use_potentials = Dict(), can_shut_wells = true)

Create a well group that can control the given set of wells.
`groups` maps group names to well names. `use_potentials` selects potential
weighting for each group (default `true`); `false` gives equal weights to wells
under group control. Wells at individual limits use their current rates.
"""
function WellGroup(wells::Vector{Symbol};
        groups = Dict{Symbol, Vector{Symbol}}(),
        use_potentials = Dict{Symbol, Bool}(),
        can_shut_wells = true,
        can_shut_injectors = can_shut_wells,
        can_shut_producers = can_shut_wells
    )
    group_to_wells = Dict{Symbol, Vector{Symbol}}()
    well_to_group = Dict{Symbol, Symbol}()
    group_to_well_numbers = Dict{Symbol, Vector{Int}}()
    all(g -> haskey(groups, g), keys(use_potentials)) || throw(ArgumentError("Unknown group in use_potentials"))
    group_use_potentials = Dict{Symbol, Bool}()
    for (group, wells_in_group) in groups
        isempty(wells_in_group) && throw(ArgumentError("Group $group must contain at least one well"))
        group_to_wells[group] = wells_in_group
        group_to_well_numbers[group] = Int[]
        group_use_potentials[group] = get(use_potentials, group, true)
        for well in wells_in_group
            !haskey(well_to_group, well) || throw(ArgumentError("Well $well is already assigned to a group"))
            well_to_group[well] = group
            idx = findfirst(==(well), wells)
            isnothing(idx) && throw(ArgumentError("Unknown well $well in group $group"))
            push!(group_to_well_numbers[group], idx)
        end
    end
    return WellGroup(wells, can_shut_producers, can_shut_injectors, well_to_group, group_to_wells, group_to_well_numbers, group_use_potentials)
end

struct FacilityVariablesForWell{T}
    idx::Int
    name::Symbol
    bottom_hole_pressure::T # Pa
    total_mass_rate::T # kg/s
    surface_aqueous_rate::T # surface m3/s
    surface_liquid_rate::T # surface m3/s
    surface_vapor_rate::T # surface m3/s
    function FacilityVariablesForWell(idx, name, bhp, qmass, qws, qos, qgs; drop_ad = false)
        if drop_ad
            bhp = Jutul.value(bhp)
            qmass = Jutul.value(qmass)
            qws = Jutul.value(qws)
            qos = Jutul.value(qos)
            qgs = Jutul.value(qgs)
        end
        bhp, qmass, qws, qos, qgs = promote(bhp, qmass, qws, qos, qgs)
        return new{typeof(bhp)}(idx, name, bhp, qmass, qws, qos, qgs)
    end
end

function FacilityVariablesForWell(model::FacilityModel, state, well::Symbol; drop_ad = false)
    sys = model.system.multiphase
    pos = get_well_position(model.domain, well)
    bhp = state.BottomHolePressure[pos]
    qmass = state.TotalSurfaceMassRate[pos]
    qw = qo = qg = zero(qmass)
    phases = get_phases(sys)
    for (i, ph) in enumerate(phases)
        rate = state.SurfacePhaseRates[i, pos]
        if ph isa AqueousPhase
            qw = rate
        elseif ph isa LiquidPhase
            qo = rate
        elseif ph isa VaporPhase
            qg = rate
        end
    end
    return FacilityVariablesForWell(pos, well, bhp, qmass, qw, qo, qg; drop_ad = drop_ad)
end

function FacilityVariablesForWell(model::FacilityModel, state::AbstractDict, well::Symbol; drop_ad = false)
    return FacilityVariablesForWell(model, JutulStorage(state), well; drop_ad = drop_ad)
end

const WellGroupModel = SimulationModel{WellGroup, <:Any, <:Any, <:Any}

struct Wells <: JutulEntity end

struct SurfacePhaseRates{T} <: JutulVariables
    phases::T
    function SurfacePhaseRates(phases = (AqueousPhase(), LiquidPhase(), VaporPhase()))
        all(x -> x isa AbstractPhase, phases) || throw(ArgumentError("All entries in phases must be of type AbstractPhase"))
        return new{typeof(phases)}(phases)
    end
end

Jutul.associated_entity(::SurfacePhaseRates) = Wells()
Jutul.values_per_entity(fmodel, rates::SurfacePhaseRates) = length(rates.phases)

"""
    SurfaceComponentRates(components)

Component mass rates at surface conditions, with one value per component and
well. These rates connect the well-top composition to the facility-side
surface flash.
"""
struct SurfaceComponentRates{T} <: JutulVariables
    components::T
end

Jutul.associated_entity(::SurfaceComponentRates) = Wells()
Jutul.values_per_entity(fmodel, rates::SurfaceComponentRates) = length(rates.components)

Base.@kwdef struct BottomHolePressure <: Jutul.ScalarVariable
    "Maximum absolute change betweeen two Newton updates (nominally Pa)"
    max_absolute_change::Union{Float64, Nothing} = nothing
    "Maximum relative change between two Newton updates."
    max_relative_change::Union{Float64, Nothing} = nothing
    scale::Float64 = si_unit(:bar)
end

Jutul.variable_scale(x::BottomHolePressure) = x.scale

Jutul.associated_entity(::BottomHolePressure) = Wells()
function Jutul.absolute_increment_limit(bhp::BottomHolePressure)
    return bhp.max_absolute_change
end

function Jutul.relative_increment_limit(bhp::BottomHolePressure)
    return bhp.max_relative_change
end

"""
    TotalSurfaceMassRate(max_absolute_change = nothing, max_relative_change = nothing)

Variable, typically representing the primary variable for a [`WellGroup`](@ref).
The variable is a single entry per well and solves for the total surface mass
rate from a well to the facility model.
"""
Base.@kwdef struct TotalSurfaceMassRate <: ScalarVariable
    "Maximum absolute change betweeen two Newton updates (nominally kg/s)"
    max_absolute_change::Union{Float64, Nothing} = nothing
    "Maximum relative change between two Newton updates. Warning: Can be dangerous if set for wells operating around zero rate."
    max_relative_change::Union{Float64, Nothing} = nothing
end

function Jutul.absolute_increment_limit(q::TotalSurfaceMassRate)
    return q.max_absolute_change
end

function Jutul.relative_increment_limit(q::TotalSurfaceMassRate)
    return q.max_relative_change
end

Base.@kwdef struct SurfaceTemperature{T} <: ScalarVariable
    "Maximum absolute change betweeen two Newton updates (nominally K)"
    max_absolute_change::Union{Float64, Nothing} = nothing
    "Maximum relative change between two Newton updates."
    max_relative_change::Union{Float64, Nothing} = nothing
    min::T = 273.15
    max::T = 1e6
end

function Jutul.absolute_increment_limit(T::SurfaceTemperature)
    return T.max_absolute_change
end

function Jutul.relative_increment_limit(T::SurfaceTemperature)
    return T.max_relative_change
end

Base.@kwdef struct SurfaceEnthalpy{T} <: ScalarVariable
    "Maximum absolute change betweeen two Newton updates (nominally J/kg)"
    max_absolute_change::Union{Float64, Nothing} = nothing
    "Maximum relative change between two Newton updates."
    max_relative_change::Union{Float64, Nothing} = nothing
    min::T = 0.0
    max::T = 1e12
end

function Jutul.absolute_increment_limit(H::SurfaceEnthalpy)
    return H.max_absolute_change
end

function Jutul.relative_increment_limit(H::SurfaceEnthalpy)
    return H.max_relative_change
end

abstract type WellTarget end
abstract type SurfaceVolumeTarget <: WellTarget end
abstract type GroupRateTarget <: WellTarget end

"""
    Perforations()

Entity that defines perforations: Connections from well cells to reservoir
cells.
"""
struct Perforations <: JutulEntity end

"""
    WellIndices()

Parameter for the connection strength between a well and the reservoir for a
given perforation. Typical values come from a combination of Peaceman's formula,
upscaling and/or history matching.
"""
struct WellIndices <: ScalarVariable end

Jutul.minimum_value(::WellIndices) = 0.0
Jutul.variable_scale(::WellIndices) = 1e-10

Jutul.associated_entity(::WellIndices) = Perforations()

function Jutul.default_parameter_values(data_domain, model, param::WellIndices, symb)
    WI = copy(data_domain[:well_index, Perforations()])
    dims = data_domain[:cell_dims, Perforations()]
    perm = data_domain[:permeability, Perforations()]
    net_to_gross = data_domain[:net_to_gross, Perforations()]
    direction = data_domain[:perforation_direction, Perforations()]
    skin = data_domain[:skin, Perforations()]
    Kh = data_domain[:Kh, Perforations()]
    radius = data_domain[:perforation_radius, Perforations()]
    drainage_radius = data_domain[:drainage_radius, Perforations()]
    T = Base.promote_type(eltype(WI), eltype(skin), eltype(radius), eltype(perm), eltype(Kh), eltype(net_to_gross), eltype(drainage_radius))
    if T != eltype(WI)
        WI = convert(Vector{T}, WI)
    end
    gdim = size(data_domain[:cell_centroids, Cells()], 1)
    for (i, val) in enumerate(WI)
        defaulted = !isfinite(val)
        if defaulted
            Δ = dims[i]
            if perm isa AbstractVector
                K = perm[i]
            else
                K = perm[:, i]
            end
            K = Jutul.expand_perm(K, gdim)
            r = radius[i]
            dir = direction[i]
            WI[i] = compute_peaceman_index(Δ, K, r, dir;
                skin = skin[i],
                Kh = Kh[i],
                net_to_gross = net_to_gross[i],
                drainage_radius = drainage_radius[i]
            )
        end
    end
    return WI
end

abstract type ScalarSegmentVariable <: ScalarVariable end
Jutul.associated_entity(::ScalarSegmentVariable) = Faces()

"""
    SegmentLength()
"""
struct SegmentRadius <: ScalarSegmentVariable end
Jutul.minimum_value(::SegmentRadius) = 0.0

function Jutul.default_parameter_values(data_domain, model, param::SegmentRadius, symb)
    cradius = data_domain[:radius, Cells()]
    return segment_average_from_cells(data_domain, cradius)
end

struct SegmentRadiusInner <: ScalarSegmentVariable end
Jutul.minimum_value(::SegmentRadiusInner) = 0.0

function Jutul.default_parameter_values(data_domain, model, param::SegmentRadiusInner, symb)
    radius_inner = data_domain[:radius_inner, Cells()]
    return segment_average_from_cells(data_domain, radius_inner)
end

function segment_average_from_cells(w::DataDomain, cval::Vector{T}) where T
    return segment_average_from_cells(physical_representation(w), cval)
end

function segment_average_from_cells(w, cval::Vector{T}) where T
    N = get_neighborship(w)
    nseg = number_of_faces(w)
    out = zeros(T, nseg)
    for segno in axes(N, 2)
        l, r = N[:, segno]
        out[segno] = (cval[r] + cval[l])/2
    end
    return out
end

struct SegmentCasingThickness <: ScalarSegmentVariable end
Jutul.minimum_value(::SegmentCasingThickness) = 0.0

function Jutul.default_parameter_values(data_domain, model, param::SegmentCasingThickness, symb)
    cell_thickness = data_domain[:casing_thickness, Cells()]
    return segment_average_from_cells(data_domain, cell_thickness)
end

struct SegmentRoughness <: ScalarSegmentVariable end
Jutul.minimum_value(::SegmentRoughness) = 0.0

function Jutul.default_parameter_values(data_domain, model, param::SegmentRoughness, symb)
    return data_domain[:roughness, Faces()]
end

struct SegmentLength <: ScalarSegmentVariable end
Jutul.minimum_value(::SegmentLength) = 0.0

function Jutul.default_parameter_values(data_domain, model, param::SegmentLength, symb)
    w = physical_representation(data_domain)
    N = get_neighborship(w)
    nseg = number_of_faces(w)
    pts = data_domain[:cell_centroids, Cells()]
    T = eltype(pts)
    L = zeros(T, nseg)
    for segno in axes(N, 2)
        l, r = N[:, segno]
        L[segno] = norm(pts[:, r] .- pts[:, l], 2)
    end
    return L
end

struct SegmentConnectionGravityDifference <: ScalarSegmentVariable end

function Jutul.default_parameter_values(data_domain, model, param::SegmentConnectionGravityDifference, symb)
    w = physical_representation(data_domain)
    N = get_neighborship(w)
    nseg = number_of_faces(w)
    pts = data_domain[:cell_centroids, Cells()]
    T = eltype(pts)
    gdz = zeros(T, nseg)
    if size(pts, 1) == 3
        for segno in axes(N, 2)
            # Old code:
            # gdz = -gravity_constant*(z[l] - z[r])
            l, r = N[:, segno]
            gdz[segno] = Jutul.gravity_constant*(pts[3, r] - pts[3, l])
        end
    end
    return gdz
end

"""
    PerforationGravityDifference()

Parameter for the height difference from the wellbore and the connected node in
the well.
"""
struct PerforationGravityDifference <: ScalarVariable end

Jutul.associated_entity(::PerforationGravityDifference) = Perforations()
function Jutul.default_parameter_values(data_domain, model, param::PerforationGravityDifference, symb)
    well = physical_representation(data_domain)
    c_cells = data_domain[:cell_centroids, Cells()]
    c_perf = data_domain[:perforation_centroids, Perforations()]
    dim = size(c_cells, 1)
    @assert dim == size(c_perf, 1) "Inconsistent dimensions between cell and perforation centroids"
    c = well.perforations.self
    if dim == 3
        z_perf = c_perf[3, :]
        z_cells = c_cells[3, c]
        dz = Jutul.gravity_constant.*(z_perf .- z_cells)
    else
        dz = zeros(length(c))
    end
    return dz
end

Base.show(io::IO, t::SurfaceVolumeTarget) = print(io, "$(typeof(t)) with value $(t.value) [m^3/s] for $(join([typeof(p) for p in lumped_phases(t)], ", "))")

"""
    BottomHolePressureTarget(`bhp`)

Bottom-hole pressure (bhp) target with target pressure value `bhp`. A well
operating under a bhp constraint will keep the well pressure at the bottom hole
(typically the top of the perforations) fixed at this value unless doing so
would violate other constraints, like the well switching from injection to
production when declared as an injector.

# Examples
```julia-repl
julia> BottomHolePressureTarget(100e5)
BottomHolePressureTarget with value 100.0 [bar]
```

"""
struct BottomHolePressureTarget{T} <: WellTarget
    value::T
end
Base.show(io::IO, t::BottomHolePressureTarget) = print(io, "BottomHolePressureTarget with value $(convert_from_si(t.value, :bar)) [bar]")

"""
    SinglePhaseRateTarget(q, phase)

Single-phase well target with value `q` specified for `phase`.

# Examples
```julia-repl
julia> SinglePhaseRateTarget(0.001, LiquidPhase())
SinglePhaseRateTarget of 0.001 [m^3/s] for LiquidPhase()
```

"""
struct SinglePhaseRateTarget{T, P} <: SurfaceVolumeTarget
    value::T
    phase::P
end

lumped_phases(t::SinglePhaseRateTarget) = (t.phase, )
"""
    SurfaceLiquidRateTarget(q)

Well target of specified liquid rate at surface conditions with value `q`.
Typically used for a [`ProducerControl`](@ref) as you have full control over the
mixture composition during injection.

Liquid rate, sometimes abbreviated LRAT, is made up of the phases that remain
liquid at surface conditions. Typically, this will be water and oil if present
in the model, but never different types of gas. If a producing becomes nearly or
completely flooded by gas the well can go to very high or even infinite flows.
It is therefore important to combine this control with a limit such as a
bottom-hole-pressure constraint.
"""
struct SurfaceLiquidRateTarget{T} <: SurfaceVolumeTarget where T<:AbstractFloat
    value::T
    function SurfaceLiquidRateTarget(v::T) where T
        if T == Float64
            isfinite(v) || throw(ArgumentError("Rate must be finite, was $v"))
        end
        return new{T}(v)
    end
end

lumped_phases(::SurfaceLiquidRateTarget) = (AqueousPhase(), LiquidPhase())

"""
    SurfaceOilRateTarget(q)

Well target of specified oil rate with value `q` at surface conditions.
Typically used for a [`ProducerControl`](@ref) as oil, for economic reasons, is
rarely injected into the subsurface. Abbreviated as ORAT in some settings.
"""
struct SurfaceOilRateTarget{T} <: SurfaceVolumeTarget where T<:AbstractFloat
    value::T
    function SurfaceOilRateTarget(v::T) where T
        if T == Float64
            isfinite(v) || throw(ArgumentError("Rate must be finite, was $v"))
        end
        return new{T}(v)
    end
end

lumped_phases(::SurfaceOilRateTarget) = (LiquidPhase(), )

"""
    SurfaceGasRateTarget(q)

Well target of specified gas rate with value `q` at surface conditions.

Often used for both [`InjectorControl`](@ref) [`ProducerControl`](@ref).
Abbreviated as GRAT in some settings. If used for production it is important to
also impose limits, as the well rate may become very high if there is little gas
present.
"""
struct SurfaceGasRateTarget{T} <: SurfaceVolumeTarget where T<:AbstractFloat
    value::T
    function SurfaceGasRateTarget(v::T) where T
        if T == Float64
            isfinite(v) || throw(ArgumentError("Rate must be finite, was $v"))
        end
        return new{T}(v)
    end
end

lumped_phases(::SurfaceGasRateTarget) = (VaporPhase(), )

"""
    SurfaceWaterRateTarget(q)

Well target of specified water rate with value `q` at surface conditions.

Often used for both [`InjectorControl`](@ref) [`ProducerControl`](@ref). If used
for production it is important to also impose limits, as the well rate may
become very high if there is little water present.
"""
struct SurfaceWaterRateTarget{T} <: SurfaceVolumeTarget where T<:AbstractFloat
    value::T
    function SurfaceWaterRateTarget(v::T) where T
        if T == Float64
            isfinite(v) || throw(ArgumentError("Rate must be finite, was $v"))
        end
        return new{T}(v)
    end
end

lumped_phases(::SurfaceWaterRateTarget) = (AqueousPhase(), )

"""
    TotalRateTarget(q)

Well target of specified total rate (sum of all phases) with value `q` at surface
conditions.

Often used for both [`InjectorControl`](@ref) [`ProducerControl`](@ref).
"""
struct TotalRateTarget{T} <: SurfaceVolumeTarget where T<:AbstractFloat
    value::T
    function TotalRateTarget(v::T) where T
        if T == Float64
            isfinite(v) || throw(ArgumentError("Rate must be finite, was $v"))
        end
        return new{T}(v)
    end
end
Base.show(io::IO, t::TotalRateTarget) = print(io, "TotalRateTarget with value $(t.value) [m^3/s]")

"""
    GroupTotalRateTarget(q)

Well target of specified total rate (sum of all phases) with value `q` at
surface conditions for a group of wells. Apply the target to all wells, and
group the wells together using `well_groups` in the reservoir model.

Often used for both [`InjectorControl`](@ref) [`ProducerControl`](@ref).
"""
struct GroupTotalRateTarget{T} <: GroupRateTarget where T<:AbstractFloat
    value::T
    function GroupTotalRateTarget(v::T) where T
        if T == Float64
            isfinite(v) || throw(ArgumentError("Rate must be finite, was $v"))
        end
        return new{T}(v)
    end
end
Base.show(io::IO, t::GroupTotalRateTarget) = print(io, "GroupTotalRateTarget with value $(t.value) [m^3/s]")

"""
    GroupSurfaceLiquidRateTarget(q)

Well target of specified liquid rate (LRAT) with value `q` at surface
conditions for a group of wells. Apply the same target to all wells in the
group defined by `well_groups`. Use positive rates for injection and negative
rates for production.
"""
struct GroupSurfaceLiquidRateTarget{T} <: GroupRateTarget where T<:AbstractFloat
    value::T
    function GroupSurfaceLiquidRateTarget(v::T) where T
        if T == Float64
            isfinite(v) || throw(ArgumentError("Rate must be finite, was $v"))
        end
        return new{T}(v)
    end
end
Base.show(io::IO, t::GroupSurfaceLiquidRateTarget) = print(io, "GroupSurfaceLiquidRateTarget with value $(t.value) [m^3/s]")

"""
    GroupSurfaceOilRateTarget(q)

Well target of specified oil rate (ORAT) with value `q` at surface
conditions for a group of wells. Apply the same target to all wells in the
group defined by `well_groups`. Use positive rates for injection and negative
rates for production.
"""
struct GroupSurfaceOilRateTarget{T} <: GroupRateTarget where T<:AbstractFloat
    value::T
    function GroupSurfaceOilRateTarget(v::T) where T
        if T == Float64
            isfinite(v) || throw(ArgumentError("Rate must be finite, was $v"))
        end
        return new{T}(v)
    end
end
Base.show(io::IO, t::GroupSurfaceOilRateTarget) = print(io, "GroupSurfaceOilRateTarget with value $(t.value) [m^3/s]")

"""
    GroupSurfaceGasRateTarget(q)

Well target of specified gas rate (GRAT) with value `q` at surface
conditions for a group of wells. Apply the same target to all wells in the
group defined by `well_groups`. Use positive rates for injection and negative
rates for production.
"""
struct GroupSurfaceGasRateTarget{T} <: GroupRateTarget where T<:AbstractFloat
    value::T
    function GroupSurfaceGasRateTarget(v::T) where T
        if T == Float64
            isfinite(v) || throw(ArgumentError("Rate must be finite, was $v"))
        end
        return new{T}(v)
    end
end
Base.show(io::IO, t::GroupSurfaceGasRateTarget) = print(io, "GroupSurfaceGasRateTarget with value $(t.value) [m^3/s]")

"""
    GroupSurfaceWaterRateTarget(q)

Well target of specified water rate (WRAT) with value `q` at surface
conditions for a group of wells. Apply the same target to all wells in the
group defined by `well_groups`. Use positive rates for injection and negative
rates for production.
"""
struct GroupSurfaceWaterRateTarget{T} <: GroupRateTarget where T<:AbstractFloat
    value::T
    function GroupSurfaceWaterRateTarget(v::T) where T
        if T == Float64
            isfinite(v) || throw(ArgumentError("Rate must be finite, was $v"))
        end
        return new{T}(v)
    end
end
Base.show(io::IO, t::GroupSurfaceWaterRateTarget) = print(io, "GroupSurfaceWaterRateTarget with value $(t.value) [m^3/s]")

individual_rate_target(t::GroupTotalRateTarget) = TotalRateTarget(t.value)
individual_rate_target(t::GroupSurfaceLiquidRateTarget) = SurfaceLiquidRateTarget(t.value)
individual_rate_target(t::GroupSurfaceOilRateTarget) = SurfaceOilRateTarget(t.value)
individual_rate_target(t::GroupSurfaceGasRateTarget) = SurfaceGasRateTarget(t.value)
individual_rate_target(t::GroupSurfaceWaterRateTarget) = SurfaceWaterRateTarget(t.value)

"""
    TotalMassRateTarget(q)

Well target of specified mass rate with value `q` (kg/s).

- `q < 0` for production control
- `q > 0` for injection control

"""
struct TotalMassRateTarget{T} <: WellTarget where T<:AbstractFloat
    value::T
    function TotalMassRateTarget(v::T) where T
        if T == Float64
            isfinite(v) || throw(ArgumentError("Mass rate must be finite, was $v"))
        end
        return new{T}(v)
    end
end
Base.show(io::IO, t::TotalMassRateTarget) = print(io, "TotalMassRateTarget with value $(t.value) [kg/s]")

"""
    TotalReservoirRateTarget(q)

Well target of specified total rate (sum of all phases) with value `q` at reservoir
conditions.

Often used for both [`InjectorControl`](@ref) [`ProducerControl`](@ref).
"""
struct TotalReservoirRateTarget{T} <: WellTarget where T<:AbstractFloat
    value::T
    function TotalReservoirRateTarget(v::T) where T
        if T == Float64
            isfinite(v) || throw(ArgumentError("Rate must be finite, was $v"))
        end
        return new{T}(v)
    end
end
Base.show(io::IO, t::TotalReservoirRateTarget) = print(io, "TotalReservoirRateTarget with value $(t.value) [m^3/s]")

"""
    HistoricalReservoirVoidageTarget(; oil = 0.0, water = 0.0, gas = 0.0)

Historical RESV target for history matching cases. See
[`ReservoirVoidageTarget`](@ref). For historical rates, the weights described in
that target are computed based on the reservoir pressure and conditions at the
previous time-step.
"""
struct HistoricalReservoirVoidageTarget{T} <: WellTarget where {T<:AbstractFloat}
    value::T
    water::T
    oil::T
    gas::T
    function HistoricalReservoirVoidageTarget(v = missing; oil = 0.0, water = 0.0, gas = 0.0)
        if ismissing(v)
            v = water + oil + gas
        end
        v, water, oil, gas = promote(v, water, oil, gas)
        return new{typeof(water)}(v, water, oil, gas)
    end
end

function HistoricalReservoirVoidageTarget(v, w)
    water, oil, gas = w
    return HistoricalReservoirVoidageTarget(
        v,
        water = w[1]*v,
        oil = w[2]*v,
        gas = w[3]*v
    )
end

Base.show(io::IO, t::HistoricalReservoirVoidageTarget) = print(io, "HistoricalReservoirVoidageTarget with value $(t.value) [m^3/s]")

"""
    ReservoirVoidageTarget(q)

RESV target for history matching cases. 

This constraint is typically set up from .DATA files for black-oil and
immiscible cases.
"""
struct ReservoirVoidageTarget{T, K} <: WellTarget where {T<:AbstractFloat, K}
    value::T
    avg_state::K
    function ReservoirVoidageTarget(v::T, s = missing) where T
        return new{T, typeof(s)}(v, s)
    end
end

struct ReservoirVolumeRateTarget{T} <: WellTarget where {T<:AbstractFloat}
    value::T
end

mutable struct ReinjectionTarget <: WellTarget
    value
    wells::Vector{Symbol}
    fraction::Float64
    function ReinjectionTarget(wells, fraction::Float64=1.0)
        if wells isa Symbol
            wells = [wells]
        end
        return new(NaN, wells, fraction)
    end
end

struct WaterCutTarget{T} <: WellTarget where {T<:AbstractFloat}
    value::T
end

struct GasOilRatioTarget{T} <: WellTarget where {T<:AbstractFloat}
    value::T
end

struct WaterGasRatioTarget{T} <: WellTarget where {T<:AbstractFloat}
    value::T
end

struct GasLiquidRatioTarget{T} <: WellTarget where {T<:AbstractFloat}
    value::T
end

"""
    DisabledTarget(q)

Disabled target used when a well is under `DisabledControl()` only. The well
will be disconnected from the surface.
"""
struct DisabledTarget <: WellTarget end
abstract type WellForce <: JutulForce end
abstract type WellControlForce <: WellForce end

"""
    default_limits(ctrl)

Create reasonable default limits for well control `ctrl`, for example to avoid
BHP injectors turning into producers.
"""
function default_limits(ctrl)
    as_limit(ctrl.target)
end

as_limit(target) = NamedTuple([Pair(translate_target_to_symbol(target, shortname = true), target.value)])
as_limit(T::DisabledTarget) = nothing
as_limit(T::HistoricalReservoirVoidageTarget) = nothing
as_limit(target::ReservoirVoidageTarget) = NamedTuple([Pair(translate_target_to_symbol(target, shortname = true), (target.value, target.avg_state))])
as_limit(target::ReinjectionTarget) = NamedTuple([Pair(translate_target_to_symbol(target, shortname = true), (Inf))])

"""
    DisabledControl()

Control that disables a well. If a well is disabled, it is disconnected from the
surface network and no flow occurs between the well and the top side. Mass
transfer can still occur inside the well, and between the well and the reservoir
unless perforations are also closed by a [`PerforationMask`](@ref).

See also [`ProducerControl`](@ref), [`InjectorControl`](@ref).
"""
struct DisabledControl{T} <: WellControlForce
    target::T
    function DisabledControl()
        t = DisabledTarget()
        new{DisabledTarget}(t)
    end
end

"""
    replace_target(ctrl, new_target)

Create new well control using `ctrl` as a template that operates under `new_target`.
"""
function replace_target

end

function replace_target(f::DisabledControl, target)
    target::DisabledTarget
    return f
end

function update_target!(ctrl, target, state_facility, state_well, facility)
    nothing
end

function update_target!(ctrl, target::ReinjectionTarget, state_facility, state_well, facility)

    q = 0.0
    for w in target.wells
        pos = get_well_position(facility.domain, w)
        qw = state_facility.TotalSurfaceMassRate[pos]
        @assert qw <= 0.0
        q -= qw
    end
    ρ = ctrl.mixture_density

    value = max(q./ρ, 1e-10)
    target.value = value

end

"""
    InjectorControl(target, mix, density = 1.0, phases = ((1, 1.0)), temperature = 293.15, enthalpy = missing)

Well control that specifies injection into the reservoir. `target` specifies the type of target and `mix` defines the
injection mass fractions for all species in the model during injection. 

For example, for a three-component system made up of CO2, H2O and H2, setting [0.1, 0.6, 0.3] would mean
that the injection stream would contain 1 part CO2, 6 parts H2O and 3 parts H2 by mass. For an immiscible
system (e.g. `LiquidPhase(), VaporPhase()`) the species corresponds to phases and [0.3, 0.7] would mean a
3 to 7 mixture of liquid and vapor by mass.

The density of the injected fluid at surface conditions is given by `density` which is defaulted to 1.0
if not given.

`enthalpy` controls the injected specific enthalpy. Supported modes are:
- `missing`: derive the injected enthalpy from the injector temperature and fluid
  energy model. Tabulated enthalpies use the injection mixture's mass fractions.
- `::Real`: use a constant injected specific enthalpy.
- `::Function`: use a callback `(p, T) -> h` evaluated at the well top node pressure and target temperature.

See also [`ProducerControl`](@ref), [`DisabledControl`](@ref).
"""
struct InjectorControl{T, R, P, M, E, TR} <: WellControlForce
    target::T
    injection_mixture::M
    mixture_density::R
    phases::P
    temperature::R
    enthalpy::E
    factor::R
    tracers::TR
    function InjectorControl(target::T, mix;
            density::Real = 1.0,
            phases = ((1, 1.0),),
            temperature::Real = 293.15,
            enthalpy = missing,
            tracers = missing,
            check = true,
            factor::Real = 1.0
        ) where {T<:WellTarget}
        density, temperature, factor = promote(density, temperature, factor)
        R = typeof(density)
        if isa(mix, Real)
            mix = [mix]
        end
        mix = vec(mix)
        if check && R == Float64
            if rate_weighted(target)
                target.value >= 0.0 || error("Injector target rate must be non-negative")
            end
            @assert sum(mix) ≈ 1
            @assert isfinite(density) && density > 0.0 "Injector density must be finite and positive"
            @assert isfinite(temperature) && temperature > 0.0 "Injector temperature must be finite and positive"
        end
        if isa(tracers, Real)
            tracers = [tracers]
        end
        new{T, R, typeof(phases), typeof(mix), typeof(enthalpy), typeof(tracers)}(target, mix, density, phases, temperature, enthalpy, factor, tracers)
    end
end

function replace_target(f::InjectorControl, target, temperature = f.temperature)
    _, fact, den, T = Base.promote(target.value, f.factor, f.mixture_density, temperature)
    return InjectorControl(
        target,
        f.injection_mixture,
        temperature = T,
        enthalpy = f.enthalpy,
        density = den,
        phases = f.phases,
        factor = fact,
        tracers = f.tracers,
        check = false
    )
end

default_limits(f::InjectorControl{T}) where T<:BottomHolePressureTarget = merge((rate_lower = MIN_ACTIVE_WELL_RATE, ), as_limit(f.target))

function Base.isequal(f::InjectorControl, g::InjectorControl)
    t_eq = f.target == g.target 
    mix_eq = f.injection_mixture == g.injection_mixture
    den_eq = f.mixture_density == g.mixture_density
    phases_eq = f.phases == g.phases
    t_eq = f.temperature == g.temperature
    f_eq = f.factor == g.factor
    if ismissing(f.enthalpy)
        e_eq = ismissing(g.enthalpy)
    else
        e_eq = f.enthalpy == g.enthalpy
    end
    if ismissing(f.tracers)
        tr_eq = ismissing(g.tracers)
    else
        tr_eq = f.tracers == g.tracers
    end
    return t_eq && mix_eq && den_eq && phases_eq && t_eq && f_eq && e_eq && tr_eq
end

"""
    ProducerControl(target; factor = 1.0, bhp_limit_scale = 1e-10)

Well control for production out of the reservoir. `target` specifies the type of target (for example `BottomHolePressureTarget()`).

For water, oil, gas and liquid rate targets, the rate target and the lower
bottom-hole pressure limit are combined in a single Fischer-Burmeister
complementarity equation. `bhp_limit_scale` [surface m^3/s/Pa] converts the
distance to the bottom-hole pressure limit to a rate in this equation. It
should be comparable to the productivity of the well: The equation reduces to
the rate equation when the well is far from the limit relative to the rate
mismatch. Setting `bhp_limit_scale = 0` disables the complementarity equation,
so that the plain rate equation is used.

See also [`DisabledControl`](@ref), [`InjectorControl`](@ref).
"""
struct ProducerControl{T, R} <: WellControlForce
    target::T
    factor::R
    bhp_limit_scale::Float64
    function ProducerControl(target::T; factor::R = 1.0, bhp_limit_scale = 1e-10, check = true) where {T<:WellTarget, R<:Real}
        if check && rate_weighted(target)
            target.value <= 0.0 || error("Producer target rate must be negative or zero, was $(target.value)")
        end
        bhp_limit_scale >= 0.0 || throw(ArgumentError("bhp_limit_scale must be non-negative, was $bhp_limit_scale"))
        return new{T, R}(target, factor, bhp_limit_scale)
    end
end

default_limits(f::ProducerControl{T}) where T<:SurfaceVolumeTarget = merge((bhp = DEFAULT_MINIMUM_PRESSURE,), as_limit(f.target)) # 1 atm
default_limits(f::ProducerControl{T}) where T<:TotalMassRateTarget = merge((bhp = DEFAULT_MINIMUM_PRESSURE,), as_limit(f.target)) # 1 atm
default_limits(f::ProducerControl{T}) where T<:BottomHolePressureTarget = merge((rate_lower = -MIN_ACTIVE_WELL_RATE,), as_limit(f.target))

function replace_target(f::ProducerControl, target)
    return ProducerControl(target, factor = f.factor, bhp_limit_scale = f.bhp_limit_scale, check = false)
end

# A zero total-rate target closes the surface connection while retaining the
# producer/injector properties. Runtime closures keep the requested control so
# it can be retried before the next timestep.
is_zero_rate_control(::Any) = false
function is_zero_rate_control(ctrl::Union{ProducerControl{<:TotalRateTarget}, InjectorControl{<:TotalRateTarget}})
    return iszero(value(ctrl.target.value))
end

effective_surface_rate(qts, ::DisabledControl) = qts
effective_surface_rate(qts, c::Union{InjectorControl, ProducerControl}) = qts*c.factor

mutable struct WellGroupConfiguration{T, O, L}
    const operating_controls::T # Currently operating control
    const requested_controls::O # The requested control (which may be different if limits are hit)
    const limits::L             # Operating limits for the wells
    step_index::Int             # Internal book-keeping of what step we are at
    function WellGroupConfiguration(; operating, limits, requested = operating, step = 0)
        new{typeof(operating), typeof(requested), typeof(limits)}(operating, requested, limits, step)
    end
end

function WellGroupConfiguration(well_symbols, control = nothing, limits = nothing, step = 0)
    if isnothing(control)
        control = Dict{Symbol, WellControlForce}()
        for s in well_symbols
            control[s] = DisabledControl()
        end
    end
    requested = deepcopy(control)
    if isnothing(limits)
        limits = Dict{Symbol, Any}()
        for s in well_symbols
            limits[s] = nothing
        end
    end
    return WellGroupConfiguration(
        operating = control,
        requested = requested,
        limits = limits,
        step = step
    )
end

function Base.copy(c::WellGroupConfiguration)
    return WellGroupConfiguration(
        operating = copy(c.operating_controls),
        requested = copy(c.requested_controls),
        limits = copy(c.limits),
        step = c.step_index
    )
end

function Jutul.numerical_type(tc::WellGroupConfiguration)
    return Float64
end

function Jutul.update_values!(old::WellGroupConfiguration, new::WellGroupConfiguration)
    for (k, v) in new.operating_controls
        old.operating_controls[k] = v
    end
    for (k, v) in new.requested_controls
        old.requested_controls[k] = v
    end
    for (k, v) in new.limits
        old.limits[k] = v
    end
    old.step_index = new.step_index
    return old
end

operating_control(cfg::WellGroupConfiguration, well::Symbol) = cfg.operating_controls[well]
current_limits(cfg::WellGroupConfiguration, well::Symbol) = cfg.limits[well]

struct ControlEquationWell <: JutulEquation
    # Equation:
    #        q_t - target = 0
    #        p|top cell - target = 0
end

struct SurfaceTemperatureEquation <: JutulEquation
    # Equation:
    #        T_surf - T|top_cell = 0
end

Base.@kwdef struct SurfaceEnthalpyEquation <: JutulEquation
    # Equation:
    #        H_surf - H|top_cell = 0
    scale::Float64 = 1e-3
end

Base.@kwdef struct BottomHolePressureEquation <: JutulEquation
    # Equation:
    #        bhp - p|top_cell = 0
    scale::Float64 = 1.0/si_unit(:bar)
end

Base.@kwdef struct SurfacePhaseRatesEquation <: JutulEquation
    # Equation: Surface phase rates calculated from well values
    scale::Float64 = 1.0/1000.0
end

Base.@kwdef struct SurfaceComponentRatesEquation <: JutulEquation
    # Equation: Component mass rates calculated from well-top values
    scale::Float64 = 1.0/1000.0
end

struct WellSegmentFlow{C, T<:AbstractVector} <: Jutul.FlowDiscretization
    cell_discretizations::C
    face_discretizations::T
    function WellSegmentFlow(cell_discretizations, face_discretizations::T) where {T<:AbstractVector}
        return new{typeof(cell_discretizations), T}(cell_discretizations, face_discretizations)
    end
    function WellSegmentFlow(well)#, z)
        # Face part
        N = get_neighborship(well)
        nf = size(N, 2)
        nc = number_of_cells(well)
        function F(i)
            l = N[1, i]
            r = N[2, i]
            return (left = l, right = r, face = i)
            # gdz =  -gravity_constant*(z[l] - z[r])
            # return (left = l, right = r, gdz = gdz, face = i)
        end
        fdisc = map(F, 1:nf)

        # Handle cell part
        cdisc = Jutul.half_face_map(N, nc)
        return new{typeof(cdisc), typeof(fdisc)}(cdisc, fdisc)
    end
end

Base.show(io::IO, t::MIME"text/plain", d::WellSegmentFlow) = print(io, "WellSegmentFlow")

function (D::WellSegmentFlow)(i, ::Faces)
    return D.face_discretizations[i]
end

function (D::WellSegmentFlow)(i, ::Cells)
    cd = D.cell_discretizations
    loc = cd.face_pos[i]:(cd.face_pos[i+1]-1)
    faces = @views cd.faces[loc]
    signs = @views cd.face_sign[loc]
    cells = @views cd.cells[loc]
    return (faces = cd.faces[loc], signs = signs, cells = cells)
end

"""
    mask = PerforationMask(mask::Vector)

Create a perforation mask. This can be passed to [`setup_forces`](@ref) for a
well under the `mask` argument. The mask should equal the number of perforations
in the well and is applied to the reference well indices in a multiplicative
fashion. For example, if a well named `:Injector` has two perforations, the
following mask would disable the first perforation and decrease the connection
strength for the second perforation by 50%:
```julia
mask = PerforationMask([0.0, 0.5])
iforces = setup_forces(W, mask = mask)
forces = setup_reservoir_forces(model, control = controls, Injector = iforces)
```
"""
struct PerforationMask{V} <: JutulForce where V<:AbstractVector
    values::V
    function PerforationMask(v::T) where T<:AbstractVecOrMat
        vals = copy(vec(v))
        for (i, value) in enumerate(vals)
            if value < 0.0
                throw(ArgumentError("Perforation mask values must be non-negative, found $value at index $i"))
            end
        end
        return new{typeof(vals)}(vals)
    end
    function PerforationMask(v::V, ::Val{:adapted}) where V<:AbstractVector
        return new{V}(v)
    end
end

import Base.copy
Base.copy(m::PerforationMask) = PerforationMask(copy(m.values))

function translate_target_to_symbol(t::T; shortname = true) where T
    info = well_target_information(t)
    if ismissing(info)
        ret = Symbol(T)
    elseif shortname
        ret = info.symbol
    else
        ret = Symbol(info.description)
    end
    return ret::Symbol
end

function well_target_information(;
        symbol::Symbol,
        description::String,
        unit_type::Symbol,
        unit_label::String,
        explanation::String = description,
        is_rate::Bool = true,
        type = missing
    )
    return (
        symbol = symbol,
        description = description,
        explanation = explanation,
        unit_label = unit_label,
        unit_type = unit_type,
        is_rate = is_rate,
        type = type
    )
end

function well_target_information(x)
    return missing
end

function well_target_information(x::Symbol)
    if endswith("$x", "_mass_rate")
        cname = "$x"[1:end-10]
        out = well_target_information(
            symbol = x,
            description = "Component mass rate for $cname component",
            unit_type = :mass,
            unit_label = "kg/s",
            is_rate = true
        )
    else
        well_target_information(Val(x))
    end
end

function well_target_information(t::Union{BottomHolePressureTarget, Val{:bhp}})
    return well_target_information(
        symbol = :bhp,
        description = "Bottom hole pressure",
        explanation = "Pressure at well bottom hole. This is often given at or near the top perforation, but can be manually set to other depths.",
        unit_type = :pressure,
        unit_label = "Pa",
        is_rate = false,
        type = BottomHolePressureTarget
    )
end

function well_target_information(t::Union{TotalRateTarget, Val{:rate}})
    return well_target_information(
        symbol = :rate,
        description = "Surface total rate",
        explanation = "Total volumetric rate at surface conditions. This is the sum of all phases. For most models, it is the sum of the mass rates divided by the prescribed surface densities. For compositional models the density is computed using a flash.",
        unit_type = :liquid_volume_surface,
        unit_label = "m³/s",
        type = TotalRateTarget
    )
end

function well_target_information(t::Union{GroupTotalRateTarget, Val{:group_rate}})
    return well_target_information(
        symbol = :group_rate,
        description = "Surface total rate for group",
        explanation = "Total volumetric rate at surface conditions for a group. This is the sum of all phases.",
        unit_type = :liquid_volume_surface,
        unit_label = "m³/s",
        type = GroupTotalRateTarget
    )
end

function well_target_information(t::Union{GroupSurfaceLiquidRateTarget, Val{:group_lrat}})
    return well_target_information(
        symbol = :group_lrat,
        description = "Surface liquid rate for group",
        explanation = "Liquid volumetric rate at surface conditions for a group of wells.",
        unit_type = :liquid_volume_surface,
        unit_label = "m³/s",
        type = GroupSurfaceLiquidRateTarget
    )
end

function well_target_information(t::Union{GroupSurfaceOilRateTarget, Val{:group_orat}})
    return well_target_information(
        symbol = :group_orat,
        description = "Surface oil rate for group",
        explanation = "Oil volumetric rate at surface conditions for a group of wells.",
        unit_type = :liquid_volume_surface,
        unit_label = "m³/s",
        type = GroupSurfaceOilRateTarget
    )
end

function well_target_information(t::Union{GroupSurfaceGasRateTarget, Val{:group_grat}})
    return well_target_information(
        symbol = :group_grat,
        description = "Surface gas rate for group",
        explanation = "Gas volumetric rate at surface conditions for a group of wells.",
        unit_type = :gas_volume_surface,
        unit_label = "m³/s",
        type = GroupSurfaceGasRateTarget
    )
end

function well_target_information(t::Union{GroupSurfaceWaterRateTarget, Val{:group_wrat}})
    return well_target_information(
        symbol = :group_wrat,
        description = "Surface water rate for group",
        explanation = "Water volumetric rate at surface conditions for a group of wells.",
        unit_type = :liquid_volume_surface,
        unit_label = "m³/s",
        type = GroupSurfaceWaterRateTarget
    )
end

function well_target_information(t::Union{TotalReservoirRateTarget, Val{:resv_rate}})
    return well_target_information(
        symbol = :resv_rate,
        description = "Surface total rate",
        explanation = "Total volumetric rate at reservoir conditions. This is the sum of all phases. For most models, it is the sum of the mass rates divided by the prescribed surface densities.",
        unit_type = :liquid_volume_reservoir,
        unit_label = "m³/s",
        type = TotalReservoirRateTarget
    )
end

function well_target_information(t::Union{SurfaceWaterRateTarget, Val{:wrat}})
    return well_target_information(
        symbol = :wrat,
        description = "Surface water rate",
        explanation = "Water volumetric rate at surface conditions. This is the water mass stream divided by the surface density of water, which is typically around 1000 kg/m³",
        unit_type = :liquid_volume_surface,
        unit_label = "m³/s",
        type = SurfaceWaterRateTarget
    )
end

function well_target_information(t::Union{SurfaceLiquidRateTarget, Val{:lrat}})
    return well_target_information(
        symbol = :lrat,
        description = "Surface water rate",
        explanation = "Liquid volumetric rate at surface conditions. This is the sum of the oil rate and the water rate.",
        unit_type = :liquid_volume_surface,
        unit_label = "m³/s",
        type = SurfaceLiquidRateTarget
    )
end

function well_target_information(t::Union{SurfaceOilRateTarget, Val{:orat}})
    return well_target_information(
        symbol = :orat,
        description = "Surface oil rate",
        explanation = "Oil rate at surface conditions. This is oil mass rate divided by the surface density of the oil phase.",
        unit_type = :liquid_volume_surface,
        unit_label = "m³/s",
        type = SurfaceOilRateTarget
    )
end

function well_target_information(t::Union{SurfaceGasRateTarget, Val{:grat}})
    return well_target_information(
        symbol = :grat,
        description = "Surface gas rate",
        explanation = "Gas rate at surface conditions. This is gas mass rate divided by the surface density of the gas phase.",
        unit_type = :gas_volume_surface,
        unit_label = "m³/s",
        type = SurfaceGasRateTarget
    )
end

function well_target_information(t::Union{ReservoirVoidageTarget, Val{:resv}})
    return well_target_information(
        symbol = :resv,
        description = "Reservoir voidage rate",
        explanation = "Reservoir voidage rate corresponds to a rate given at averaged pressure at reservoir conditions.",
        unit_type = :liquid_volume_reservoir,
        unit_label = "m³/s"
    )
end

function well_target_information(t::Union{HistoricalReservoirVoidageTarget, Val{:resv_history}})
    return well_target_information(
        symbol = :resv_history,
        description = "Historical reservoir voidage rate",
        explanation = "Historical reservoir voidage rate is a special rate used to match observed production rates.",
        unit_type = :liquid_volume_reservoir,
        unit_label = "m³/s",
        type = HistoricalReservoirVoidageTarget
    )
end

function well_target_information(t::Union{ReservoirVolumeRateTarget, Val{:rvolrat}})
    return well_target_information(
        symbol = :rvolrat,
        description = "Reservoir rate",
        explanation = "Total volumetric rate at BHP conditions. This is the sum of all phases.",
        unit_type = :liquid_volume_reservoir,
        unit_label = "m³/s"
    )
end

function well_target_information(t::Val{:mass_rate})
    return well_target_information(
        symbol = :mass_rate,
        description = "Total mass rate",
        explanation = "Total mass rate passing into or out from reservoir from well.",
        unit_type = :mass,
        unit_label = "kg/s"
    )
end

function well_target_information(t::Val{:power})
    return well_target_information(
        symbol = :power,
        description = "Thermal power",
        explanation = "Energy rate passing into or out from reservoir from well. The value of a single well depends on the reference of the enthalpy.",
        unit_type = :energy,
        unit_label = "J/s"
    )
end

function well_target_information(t::Val{:control})
    return well_target_information(
        symbol = :control,
        description = "Control",
        explanation = "Type of control in use by well.",
        unit_type = :none,
        unit_label = "-",
        is_rate = false
    )
end

function well_target_information(t::Val{:temperature})
    return well_target_information(
        symbol = :temperature,
        description = "Well temperature",
        explanation = "Temperature at well bottom hole. This is often given at or near the top perforation, but can be manually set to other depths.",
        unit_type = :absolute_temperature,
        unit_label = "°K",
        is_rate = false
    )
end

function well_target_information(t::Val{:gor})
    return well_target_information(
        symbol = :gor,
        description = "Gas-oil-ratio",
        explanation = "Gas-oil ratio of production stream at surface conditions",
        unit_type = :id,
        unit_label = "",
        is_rate = false
    )
end

function well_target_information(t::Val{:wcut})
    return well_target_information(
        symbol = :wcut,
        description = "Water cut",
        explanation = "Volume fraction water in liquid production stream at surface conditions",
        unit_type = :id,
        unit_label = "",
        is_rate = false
    )
end

function well_target_information(t::Union{TotalMassRateTarget, Val{:mrat}})
    return well_target_information(
        symbol = :mrat,
        description = "Total mass rate",
        explanation = "Total mass rate of fluids for the well. Can be used both for production wells (specifying produced mass flow) and injection wells (specifying injected mass flow).",
        unit_type = :mass,
        unit_label = "kg/s",
        is_rate = true,
        type = TotalMassRateTarget
    )
end

function well_target_information(t::Union{ReinjectionTarget, Val{:reinjection}})
    return well_target_information(
        symbol = :reinjection,
        description = "Reinjection rate",
        explanation = "Reinjection rate target for wells used for reinjection of produced fluids.",
        unit_type = :mass,
        is_rate = true,
        unit_label = "kg/s",
        type = ReinjectionTarget
    )
end

function well_target_information(t::Union{WaterCutTarget, Val{:wwct}})
    return well_target_information(
        symbol = :wwct,
        description = "Surface water cut",
        explanation = "Water volumetric rate at surface conditions divided by the total liquid volumetric rate at surface conditions.",
        unit_type = :id,
        unit_label = "-",
        type = WaterCutTarget
    )
end

function well_target_information(t::Union{GasOilRatioTarget, Val{:gor}})
    return well_target_information(
        symbol = :gor,
        description = "Surface gas-oil ratio",
        explanation = "Gas-oil ratio of production stream at surface conditions.",
        unit_type = :u_rs,
        unit_label = "m³/m³",
        type = GasOilRatioTarget
    )
end

function well_target_information(t::Union{WaterGasRatioTarget, Val{:wgr}})
    return well_target_information(
        symbol = :wgr,
        description = "Surface water-gas ratio",
        explanation = "Water-gas ratio of production stream at surface conditions.",
        unit_type = :u_rv,
        unit_label = "m³/m³",
        type = WaterGasRatioTarget
    )
end

function well_target_information(t::Union{GasLiquidRatioTarget, Val{:glr}})
    return well_target_information(
        symbol = :glr,
        description = "Surface gas-liquid ratio",
        explanation = "Gas-liquid ratio of production stream at surface conditions.",
        unit_type = :u_rv,
        unit_label = "m³/m³",
        type = GasLiquidRatioTarget
    )
end

function realize_control_for_reservoir(state, ctrl, model, dt)
    return (ctrl, false)
end
