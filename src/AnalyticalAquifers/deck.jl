const ANALYTICAL_KEYWORDS = ("AQUCT", "AQUFETP", "AQUFLUX")
const AQUIFER_SECTIONS = ("GRID", "PROPS", "SOLUTION")

function aquifer_records(datafile, kw)
    return Iterators.flatten(
        get(get(datafile, section, Dict()), kw, ()) for section in AQUIFER_SECTIONS
    )
end

aquifer_label(id) = Symbol("Aquifer", id)

function deck_aquifers(reservoir, datafile; include_schedule)
    definitions = Dict{Int, Tuple{String, Vector{Any}}}()
    for kw in ANALYTICAL_KEYWORDS
        for record in aquifer_records(datafile, kw)
            id = record[1]
            haskey(definitions, id) && throw(ArgumentError("Multiple definitions for analytical aquifer $id."))
            definitions[id] = (kw, record)
        end
    end
    if include_schedule
        for step in datafile["SCHEDULE"]["STEPS"]
            for kw in ("AQUCT", "AQUFETP", "AQUANCON")
                haskey(step, kw) && throw(ArgumentError("Scheduled changes to $kw are unsupported."))
            end
            for record in get(step, "AQUFLUX", ())
                id = record[1]
                if !haskey(definitions, id)
                    definitions[id] = ("AQUFLUX", Any[id, 0.0])
                elseif definitions[id][1] != "AQUFLUX"
                    throw(ArgumentError("Scheduled AQUFLUX refers to pressure-driven aquifer $id."))
                end
            end
        end
    end
    aquifers = AquiferDomain[]
    props = get(datafile, "PROPS", Dict())
    tables = get(props, "AQUTAB", ())
    connections = collect(aquifer_records(datafile, "AQUANCON"))
    gravity = gravity_constant
    if get(datafile["RUNSPEC"], "NOGRAV", false)
        gravity = 0.0
    end
    for id in sort!(collect(keys(definitions)))
        kw, record = definitions[id]
        system = deck_aquifer_system(Val(Symbol(kw)), record, tables)
        cells, weights = deck_aquifer_connections(reservoir, connections, id, system)
        if isempty(cells) && !any(r -> r[1] == id, connections)
            continue
        elseif isempty(cells)
            throw(ArgumentError("AQUANCON has no active connections for aquifer $id."))
        end
        push!(aquifers, setup_aquifer(system, cells; name = aquifer_label(id), weights, gravity))
    end
    return aquifers, Dict(aquifer_label(id) => def for (id, def) in pairs(definitions))
end

function deck_aquifer_system(::Val{:AQUCT}, rec, tables)
    id, depth, pressure, perm, poro, comp, radius, thickness, angle, _, table_id = rec
    table = nothing
    if table_id != 1
        ix = table_id - 1
        1 <= ix <= length(tables) || throw(ArgumentError("AQUCT aquifer $id references missing AQUTAB $table_id."))
        table = tables[ix]
    end
    # AQUCT can default the datum pressure to equilibrium. The initial
    # reservoir state is available later, before parameters are collected.
    return CarterTracyAquifer(;
        initial_pressure = default_datum_pressure(pressure), datum_depth = depth,
        permeability = perm, porosity = poro, compressibility = comp, inner_radius = radius,
        thickness, influence_angle = angle, influence_table = table
    )
end

function deck_aquifer_system(::Val{:AQUFETP}, rec, tables)
    _, depth, pressure, volume, comp, productivity = rec
    return FetkovichAquifer(;
        initial_pressure = default_datum_pressure(pressure), datum_depth = depth,
        initial_water_volume = volume, compressibility = comp, productivity_index = productivity
    )
end

deck_aquifer_system(::Val{:AQUFLUX}, rec, tables) = ConstantFluxAquifer(water_flux = rec[2])

function default_datum_pressure(pressure)
    if isnan(pressure)
        return 1.0
    end
    return pressure
end

function deck_aquifer_connections(reservoir, connections, id, system)
    cells = Int[]
    weights = Float64[]
    seen = Set{Int}()
    for rec in connections
        rec[1] == id || continue
        uppercase(rec[11]) == "NO" ||
            throw(ArgumentError("AQUANCON interior connections are unsupported for aquifer $id."))
        faces, connected = JutulDarcy.aquifer_connections_to_boundary_faces(
            reservoir, rec[2:7]..., uppercase(rec[8])
        )
        for (face, cell) in zip(faces, connected)
            face in seen && throw(ArgumentError("Aquifer $id has multiple AQUANCON entries for boundary face $face."))
            push!(seen, face)
            area = rec[9]
            if isnan(area) || system isa ConstantFluxAquifer
                area = reservoir[:boundary_areas][face]
            end
            weight = area*rec[10]
            push!(cells, cell)
            push!(weights, weight)
        end
    end
    return cells, weights
end

function initialize_deck_aquifers!(model, state0, aquifers, definitions, props)
    isempty(aquifers) && return
    reservoir = model[:Reservoir]
    state = state0[:Reservoir]
    phase = water_phase(reservoir.system)
    if any(aq -> aq.system isa PressureDrivenAquifer && isnan(definitions[aq.name][2][3]), aquifers)
        state = Jutul.evaluate_all_secondary_variables(reservoir, state)
    end
    ref = reference_densities(reservoir.system)[phase]
    if haskey(props, "PVTW") || haskey(props, "PVTW_EXTENDED")
        pvtw = JutulDarcy.deck_pvt_water(props).tab
    else
        pvtw = nothing
    end
    densities = get(props, "DENSITY", nothing)
    for input in aquifers
        aq = model[input.name]
        aq.system isa PressureDrivenAquifer || continue
        kw, rec = definitions[input.name]
        id = first(rec)
        pvt_id = rec[7]
        if kw == "AQUCT"
            pvt_id = rec[10]
        end
        pvt_id >= 1 || throw(ArgumentError("Aquifer $id has an invalid PVT region $pvt_id."))
        if !isnothing(pvtw) && pvt_id > length(pvtw)
            throw(ArgumentError("Aquifer $id references missing water PVT region $pvt_id."))
        end
        if !isnothing(densities)
            rho_surface = densities[pvt_id][2]
        else
            rho_surface = ref
        end
        datum = rec[2]
        p_aq = rec[3]
        if isnan(p_aq)
            centroids = reservoir.data_domain[:cell_centroids]
            p_aq = 0.0
            for (c, weight) in zip(input.cells, input.weights)
                p = water_pressure(state, reservoir, phase, c)
                density = state[:PhaseMassDensities][phase, c]
                depth = centroids[3, c]
                p_aq += weight*(p - input.gravity*density*(depth - datum))
            end
        end
        density, viscosity = deck_aquifer_water_properties(pvtw, pvt_id, p_aq, rho_surface)
        data = aq.data_domain
        data[:InitialPressure] = [p_aq]
        data[:WaterDensity] = [density]
        if aq.system isa CarterTracyAquifer
            data[:WaterViscosity] = [viscosity]
        end
    end
    return nothing
end

function deck_aquifer_water_properties(pvtw, region, pressure, reference_density)
    if isnothing(pvtw)
        return reference_density, 1e-3
    end
    table = pvtw[region]
    density = reference_density*JutulDarcy.shrinkage(table, pressure)
    return density, JutulDarcy.viscosity(table, pressure)
end

function deck_aquifer_forces(model, datafile, ncontrols)
    steps = datafile["SCHEDULE"]["STEPS"]
    overrides = Dict{Symbol, NamedTuple{(:water_flux,), Tuple{Float64}}}()
    forces = typeof(overrides)[]
    for step in Iterators.take(steps, ncontrols)
        for (id, flux) in get(step, "AQUFLUX", ())
            label = aquifer_label(id)
            if haskey(model.models, label)
                isfinite(flux) || throw(ArgumentError("Scheduled AQUFLUX for aquifer $id must be finite."))
                overrides[label] = (water_flux = flux,)
            end
        end
        push!(forces, copy(overrides))
    end
    return forces
end
