# van Everdingen–Hurst infinite radial aquifer, constant terminal rate.
const DEFAULT_INFLUENCE_TIMES = [
    0.01, 0.05, 0.1, 0.15, 0.2, 0.25, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 1.0,
    1.5, 2, 2.5, 3, 4, 5, 6, 7, 8, 9, 10, 15, 20, 25, 30, 40, 50, 60, 70, 80,
    90, 100, 150, 200, 250, 300, 400, 500, 600, 700, 800, 900, 1000, 2000, 5000, 8000, 10000
]
const DEFAULT_INFLUENCE_PRESSURES = [
    0.112, 0.229, 0.315, 0.376, 0.424, 0.469, 0.503, 0.564, 0.616, 0.659, 0.702,
    0.735, 0.772, 0.802, 0.927, 1.020, 1.101, 1.169, 1.275, 1.362, 1.436, 1.500,
    1.556, 1.604, 1.651, 1.829, 1.960, 2.067, 2.147, 2.282, 2.388, 2.476, 2.550,
    2.615, 2.672, 2.723, 2.921, 3.064, 3.173, 3.263, 3.406, 3.516, 3.608, 3.684,
    3.750, 3.809, 3.860, 4.1801, 4.6350, 4.8732, 4.9815
]

"""
    CarterTracyAquifer(; kwarg...)

Carter–Tracy aquifer. All inputs use SI units except `influence_angle`.

# Keyword arguments

- `initial_pressure`: Initial aquifer pressure at the datum, in Pa.
- `datum_depth`: Datum depth, positive downwards, in m.
- `permeability`: Aquifer permeability in m².
- `porosity`: Aquifer porosity in (0, 1].
- `compressibility`: Total aquifer compressibility in 1/Pa.
- `inner_radius`: Inner aquifer radius in m.
- `thickness`: Aquifer thickness in m.
- `influence_angle = 360.0`: Aquifer angle in degrees, in (0, 360].
- `water_density = 1000.0`: Water density for the hydrostatic head, in kg/m³.
- `water_viscosity = 1e-3`: Water viscosity in Pa s.
- `influence_table = nothing`: Optional two-column matrix of dimensionless time
  and pressure. Defaults to the infinite radial influence table. Interpolation
  and extrapolation are linear.
"""
function CarterTracyAquifer(;
        initial_pressure,
        datum_depth,
        permeability,
        porosity,
        compressibility,
        inner_radius,
        thickness,
        influence_angle = 360.0,
        water_density = 1000.0,
        water_viscosity = 1e-3,
        influence_table = nothing
    )
    if isnothing(influence_table)
        times = DEFAULT_INFLUENCE_TIMES
        pressures = DEFAULT_INFLUENCE_PRESSURES
    else
        size(influence_table, 2) == 2 ||
            throw(ArgumentError("influence_table must have two columns, got size $(size(influence_table))."))
        times = influence_table[:, 1]
        pressures = influence_table[:, 2]
        length(times) >= 2 ||
            throw(ArgumentError("influence_table must have at least two rows, got $(length(times))."))
        for i in eachindex(times)
            t = times[i]
            isfinite(t) && t >= 0 ||
                throw(ArgumentError("influence_table time at row $i must be finite and nonnegative, got $t."))
            if i > firstindex(times)
                t > times[i-1] ||
                    throw(ArgumentError("influence_table time at row $i must exceed $(times[i-1]), got $t."))
            end
            p = pressures[i]
            isfinite(p) ||
                throw(ArgumentError("influence_table pressure at row $i must be finite, got $p."))
        end
    end
    check_positive(; permeability, porosity, compressibility, inner_radius,
        thickness, influence_angle, water_density, water_viscosity)
    porosity <= 1 || throw(ArgumentError("porosity must be at most 1, got $porosity."))
    influence_angle <= 360 ||
        throw(ArgumentError("influence_angle must be at most 360 degrees, got $influence_angle."))
    check_datum(initial_pressure, datum_depth)
    parameters = (
        InitialPressure = initial_pressure,
        DatumDepth = datum_depth,
        WaterDensity = water_density,
        WaterViscosity = water_viscosity,
        Permeability = permeability,
        Porosity = porosity,
        Compressibility = compressibility,
        InnerRadius = inner_radius,
        Thickness = thickness,
        InfluenceAngle = influence_angle
    )
    influence = get_1d_interpolator(times, pressures; cap_endpoints = false, constant_dx = false)
    return CarterTracyAquifer(parameters, influence)
end

"""
    FetkovichAquifer(; kwarg...)

Fetkovich aquifer with SI inputs.

# Keyword arguments

- `initial_pressure`: Initial aquifer pressure at the datum, in Pa.
- `datum_depth`: Datum depth, positive downwards, in m.
- `initial_water_volume`: Initial surface water volume in m³.
- `compressibility`: Aquifer compressibility in 1/Pa.
- `productivity_index`: Productivity index in surface m³/(Pa s).
- `water_density = 1000.0`: Water density for the hydrostatic head, in kg/m³.
"""
function FetkovichAquifer(;
        initial_pressure,
        datum_depth,
        initial_water_volume,
        compressibility,
        productivity_index,
        water_density = 1000.0
    )
    check_positive(; initial_water_volume, compressibility, productivity_index, water_density)
    check_datum(initial_pressure, datum_depth)
    return FetkovichAquifer((
        InitialPressure = initial_pressure,
        DatumDepth = datum_depth,
        WaterDensity = water_density,
        InitialWaterVolume = initial_water_volume,
        Compressibility = compressibility,
        ProductivityIndex = productivity_index
    ))
end

"""
    ConstantFluxAquifer(; water_flux)

Aquifer with a prescribed signed water flux in surface m³/(m² s). Positive
`water_flux` adds water to the reservoir.
"""
function ConstantFluxAquifer(; water_flux)
    isfinite(water_flux) || throw(ArgumentError("water_flux must be finite, got $water_flux."))
    return ConstantFluxAquifer((WaterFlux = water_flux,))
end

function check_positive(; kwarg...)
    for (name, val) in pairs(kwarg)
        isfinite(val) && val > 0 ||
            throw(ArgumentError("$name must be finite and positive, got $val."))
    end
end

function check_datum(initial_pressure, datum_depth)
    check_positive(; initial_pressure)
    isfinite(datum_depth) ||
        throw(ArgumentError("datum_depth must be finite, got $datum_depth."))
end

"""
    setup_aquifer(cells; type = :carter_tracy, kwarg...)
    setup_aquifer(aquifer, cells; name = :Aquifer, weights = ones(length(cells)),
        gravity = gravity_constant)

Connect an analytical aquifer to active reservoir cell indices. Pass the result
to `setup_reservoir_model` with the `aquifers` keyword.

# Keyword arguments

- `type = :carter_tracy`: Choose `:carter_tracy`, `:fetkovich` or `:constant_flux`.
  Remaining keywords define the aquifer using [`CarterTracyAquifer`](@ref),
  [`FetkovichAquifer`](@ref) or [`ConstantFluxAquifer`](@ref), respectively.
- `name = :Aquifer`: Unique submodel name.
- `weights = ones(length(cells))`: Relative connection strengths for pressure
  driven aquifers (normalized automatically), or effective areas in m² for a
  constant flux aquifer.
- `gravity = gravity_constant`: Gravitational acceleration in m/s². Set to zero
  to disable hydrostatic corrections.

# Example

```julia
aquifer = setup_aquifer([1, 2]; type = :fetkovich,
    initial_pressure = 20e6, datum_depth = 1000.0,
    initial_water_volume = 1e8, compressibility = 1e-9,
    productivity_index = 1e-8)
model = setup_reservoir_model(domain, system; aquifers = aquifer)
```
"""
function setup_aquifer(cells;
        type = :carter_tracy,
        name::Symbol = :Aquifer,
        weights = ones(length(cells)),
        gravity = gravity_constant,
        kwarg...
    )
    if type == :carter_tracy
        aquifer = CarterTracyAquifer(; kwarg...)
    elseif type == :fetkovich
        aquifer = FetkovichAquifer(; kwarg...)
    elseif type == :constant_flux
        aquifer = ConstantFluxAquifer(; kwarg...)
    else
        throw(ArgumentError("Aquifer type must be :carter_tracy, :fetkovich or :constant_flux, got $type."))
    end
    return setup_aquifer(aquifer, cells; name, weights, gravity)
end

function setup_aquifer(aquifer::AbstractAnalyticalAquifer, cells;
        name::Symbol = :Aquifer,
        weights = ones(length(cells)),
        gravity = gravity_constant
    )
    isempty(cells) && throw(ArgumentError("Aquifer $name must connect to at least one cell, got $cells."))
    length(cells) == length(weights) ||
        throw(ArgumentError("Aquifer $name has $(length(cells)) cells but $(length(weights)) weights."))
    for cell in cells
        cell isa Integer && cell > 0 ||
            throw(ArgumentError("Aquifer $name cell indices must be positive integers, got $cell."))
    end
    for weight in weights
        isfinite(weight) && weight >= 0 ||
            throw(ArgumentError("Aquifer $name weights must be finite and nonnegative, got $weight."))
    end
    total_weight = sum(weights)
    isfinite(total_weight) && total_weight > 0 ||
        throw(ArgumentError("Aquifer $name weights must have a finite positive sum, got $total_weight."))
    isfinite(gravity) || throw(ArgumentError("Aquifer $name gravity must be finite, got $gravity."))
    weights = collect(weights)
    if aquifer isa PressureDrivenAquifer
        weights = weights ./ total_weight
    end
    return AquiferDomain(name, aquifer, collect(Int, cells), weights, gravity)
end

function aquifer_model(aquifer::AquiferDomain, context)
    parameters = DataDomain(aquifer)
    for (key, val) in pairs(aquifer.system.parameters)
        parameters[key] = [val]
    end
    return SimulationModel(aquifer, aquifer.system; context, data_domain = parameters)
end
