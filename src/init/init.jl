
"""
    equilibriate_state(model, contacts)

Equilibrates the state of the given model based on the provided contacts.

# Arguments
- `model`: The model whose state needs to be equilibrated.
- `contacts`: The nph contact depths.
- `datum_depth`: The reference depth for the datum (optional, defaults to
  highest point in mesh).
- `datum_pressure`: The pressure at the datum depth (defaults to approximately 1
  atm).

# Keyword Arguments
- `cells`: The cells to be equilibrated.
- `rs`: Solution gas-oil ratio (blackoil).
- `rv`: Vapor-oil ratio (blackoil).
- `composition`: The composition vs depth (compositional).
- `kwarg`: Additional keyword arguments.

# Returns
- The equilibrated state of the model.
"""
function equilibriate_state(model, contacts,
        datum_depth = missing,
        datum_pressure = JutulDarcy.DEFAULT_MINIMUM_PRESSURE;
        cells = missing,
        rs = missing,
        rv = missing,
        composition = missing,
        kwarg...
    )
    model = reservoir_model(model)
    D = model.data_domain
    G = physical_representation(D)
    cc = D[:cell_centroids]
    if ismissing(cells)
        cells = 1:number_of_cells(G)
        pts = view(cc, 3, :)
    else
        pts = view(cc, 3, cells)
    end

    if ismissing(datum_depth)
        datum_depth = minimum(pts)
    end
    sys = model.system

    init = Dict{Symbol, Any}()
    init = equilibriate_state!(init, pts, model, sys, contacts, datum_depth, datum_pressure;
        cells = cells, rv = rv, rs = rs, composition = composition, kwarg...
    )

    is_blackoil = sys isa StandardBlackOilSystem
    if is_blackoil
        sat = init[:Saturations]
        pressure = init[:Pressure]
        nph, nc = size(sat)

        if has_disgas(sys)
            if ismissing(rs)
                Rs = zeros(nc)
            else
                Rs = rs.(pts)
            end
            init[:Rs] = Rs
        end
        if has_vapoil(sys)
            if ismissing(rv)
                Rv = zeros(nc)
            else
                Rv = rv.(pts)
            end
            init[:Rv] = Rv
        end
    end
    is_compositional = sys isa CompositionalSystem
    if is_compositional
        @assert !ismissing(composition)
        has_wat = has_other_phase(sys)
        nc = length(init[:Pressure])
        ncomp = number_of_components(sys) - has_wat
        zmf = zeros(ncomp, nc)
        for i in 1:nc
            zmf[:, i] = composition(pts[i])
        end
        init[:OverallMoleFractions] = zmf
    end
    if (is_compositional || is_blackoil) && has_other_phase(sys)
        init[:ImmiscibleSaturation] = init[:Saturations][1, :]
    end
    return init
end

function equilibriate_state(model, equil::EquilibriumRegion{R}; cache = Dict(), cell_nz = missing) where R
    sys = model.system
    phases = get_phases(sys)
    phase_ix = [i for i in phase_indices(sys)]
    nph = length(phases)
    nph in (1, 2, 3) || error("Only 1, 2, or 3 phases are supported for equilibriation with EquilibriumRegion.")

    has_water = AqueousPhase() in phases
    has_oil = LiquidPhase() in phases
    has_gas = VaporPhase() in phases

    function check_pair(c, pc_c, name)
        !isnan(c) || throw(ArgumentError("$name cannot be defaulted for this system."))
        isfinite(pc_c) || throw(ArgumentError("Capillary pressure at contact (pc_$name) is not finite."))
    end
    cells = equil.cells
    if ismissing(cells)
        cells = 1:number_of_cells(model.domain)
    end
    nc = length(cells)
    # s_min = vector of vectors, [swmin, somin, sgmin]
    s_min = []
    s_max = []
    swcon, swmax = swcon_and_swmax_for_cells(model, cells)

    for phase in phases
        # s_min for water = swcon
        # s_max for water = s_max from relperm
        # s_max for oil/gas = 1 - swcon
        # s_min for oil/gas = 0
        if phase == AqueousPhase()
            push!(s_min, swcon)
            push!(s_max, swmax)
        else
            push!(s_min, zeros(nc))
            push!(s_max, ones(nc) .- swcon)
        end
    end

    contacts = R[]
    contacts_pc = R[]
    if has_water && has_oil
        push!(contacts, equil.woc)
        push!(contacts_pc, equil.pc_woc)
        check_pair(equil.woc, equil.pc_woc, "woc")
    elseif has_water && has_gas
        push!(contacts, equil.wgc)
        push!(contacts_pc, equil.pc_wgc)
        check_pair(equil.wgc, equil.pc_wgc, "wgc")
    end
    if has_oil && has_gas
        push!(contacts, equil.goc)
        push!(contacts_pc, equil.pc_goc)
        check_pair(equil.goc, equil.pc_goc, "goc")
    end
    init = equilibriate_state(model,
        s_min = s_min,
        s_max = s_max,
        contacts,
        equil.datum_depth,
        equil.datum_pressure;
        contacts_pc = contacts_pc,
        T_z = equil.temperature_vs_depth,
        rs = equil.rs_vs_depth,
        rv = equil.rv_vs_depth,
        composition = equil.composition_vs_depth,
        cells = equil.cells,
        density_function = equil.density_function,
        pvtnum = equil.pvtnum,
        satnum = equil.satnum,
        cell_nz = cell_nz,
        cache = cache,
        equil.kwarg...
    )
    init[:Saturations] = init[:Saturations][phase_ix, :]
    return init
end

function equilibriate_state!(init, depths, model, sys, contacts, depth, datum_pressure;
        cells = 1:length(depths),
        T_z = missing,
        sw = missing,
        s_min = missing,
        output_pressures = false,
        cache = Dict(),
        kwarg...
    )

    nph = number_of_phases(sys)
    ref_phase = get_reference_phase_index(model.system)

    if ismissing(s_min)
        # For the outer definition we can do better here than just zeros and
        # ones, but we need the model to determine the correct swcon values.
        kr_def = get(model.secondary_variables, :RelativePermeabilities, nothing)
        if kr_def isa ReservoirRelativePermeabilities
            phases = get_phases(sys)
            nph = length(phases)
            water_ix = findfirst(x -> x isa AqueousPhase, get_phases(sys))
            if !isnothing(water_ix)
                swcon = map(x -> x.connate, kr_def.krw)
                s_min = Vector{Vector{Float64}}()
                for _ in 1:nph
                    push!(s_min, zeros(length(cells)))
                end
                for (i, c) in enumerate(cells)
                    reg = region(kr_def.regions, c)
                    s_min[water_ix][i] = swcon[reg]
                end
            end
        end
    end

    pressures, s, pc, active_phase = equilibriate_phase_pressures_and_saturations(model, depths, depth, contacts, datum_pressure, cells;
        s_min = s_min,
        T_z = T_z,
        # cache = cache,
        kwarg...
    )

    if nph > 1
        relperm = model.secondary_variables[:RelativePermeabilities]
        if !ismissing(sw)
            nph = size(s, 1)
            for i in axes(s, 2)
                if pressures[2, i] - pressures[1, i] < 0.0
                    continue
                end
                s0 = s[:, i]
                sw_i = sw[i]
                if !ismissing(s_min)
                    sw_i = max(sw_i, s_min[1][i])
                end
                s[1, i] = sw_i
                s_rem = 0.0
                for ph in 2:nph
                    s_rem += s[ph, i]
                end
                if s_rem ≈ 0
                    s[2:end, i] .= 0.0
                    ph = max(2, current_phase_index(depths[i], contacts))
                    s[ph, i] = 1 - sw_i
                else
                    scale = (1 - sw_i)/max(s_rem, 1e-20)
                    for ph in 2:nph
                        s[ph, i] *= scale
                    end
                    sT = sum(s[:, i])
                    if !isapprox(sT, 1.0, atol = 1e-8)
                        @warn "$s0 $(sw[i]) $scale Was $sT, not 1.0"
                    end
                end
            end
        end
        use_mobility_check = true
        if use_mobility_check
            if relperm isa ReservoirRelativePermeabilities
                nc_total = number_of_cells(model.domain)
                T_S = eltype(s)
                kr_key = (:krs, T_S)
                if !haskey(cache, kr_key)
                    buf1 = zeros(T_S, nph, nc_total)
                    buf2 = zeros(T_S, nph, nc_total)
                    cache[kr_key] = (buf1, buf2)
                end
                kr, s_eval = cache[kr_key]
                size(kr) == (nph, nc_total) || error("Cache size mismatch for kr")
                size(s_eval) == (nph, nc_total) || error("Cache size mismatch for s_eval")
                s_eval::Matrix{T_S}
                kr::Matrix{T_S}
                s_eval[:, cells] .= s
                phases = get_phases(sys)
                phase_ind = phase_indices(model.system)
                if length(phases) == 3
                    if ismissing(s_min)
                        s_min_T = Float64
                    else
                        s_min_T = eltype(s_min[1])
                    end
                    sw_key = (:swcon, s_min_T)
                    if !haskey(cache, sw_key)
                        cache[sw_key] = zeros(s_min_T, nc_total)
                    end
                    swcon = cache[sw_key]
                    swcon::Vector{s_min_T}
                    if AqueousPhase() in phases && !ismissing(s_min)
                        swcon[cells] .= s_min[1]
                    end
                    for c in cells
                        update_three_phase_relperm!(kr, relperm, phase_ind, s_eval, nothing, c, swcon[c], nothing, nothing)
                    end
                else
                    ph = relperm.phases
                    if ph == :wo
                        kr1, kr2 = relperm.krw, relperm.krow
                    elseif ph == :og
                        kr1, kr2 = relperm.krog, relperm.krg
                    else
                        @assert ph == :wg
                        kr1, kr2 = relperm.krw, relperm.krg
                    end
                    for c in cells
                        update_two_phase_relperm!(kr, relperm, kr1, kr2, nothing, nothing, phase_ind, s_eval, nothing, c, nothing, nothing)
                    end
                end
                kr = kr[:, cells]
            else
                if size(s, 1) > 1
                    jutul_message("Initialization", "Variable RelativePermeabilities is not a ReservoirRelativePermeabilities, skipping mobility check for reference pressure.")
                end
                kr = copy(s)
            end
        else
            active_phase = missing
            kr = copy(s)
        end
        init[:Saturations] = s
        init[:Pressure] = init_reference_pressure(pressures, contacts, kr, active_phase, pc, ref_phase)
    else
        p = copy(vec(pressures))
        init[:Pressure] = p
        init[:Saturations] = ones(1, length(p))
    end
    if output_pressures
        init[:EquilibriationPressures] = pressures
    end

    if !ismissing(T_z)
        init[:Temperature] = T_z.(depths)
    end

    return init
end

function equilibrium_phase_density(p, z, ::Val{ph}, rho::DeckPhaseMassDensities, T_z, fake_state, model, rs, rv, composition, fake_cell_ix, reg) where ph
    pvtnum = only(reg)
    sys = model.system
    rho_s = JutulDarcy.reference_densities(sys)
    phases = JutulDarcy.get_phases(sys)
    disgas = JutulDarcy.has_disgas(sys)
    vapoil = JutulDarcy.has_vapoil(sys)

    if disgas || vapoil
        if JutulDarcy.has_other_phase(sys)
            _, rhoOS, rhoGS = rho_s
        else
            rhoOS, rhoGS = rho_s
        end
    end
    pvt = rho.pvt
    pvt_i = pvt[ph]
    if phases[ph] == LiquidPhase() && disgas
        rs_max = table_by_region(sys.rs_max, pvtnum)
        Rs = min(rs(z), rs_max(p))
        b = JutulDarcy.shrinkage(pvt_i, reg, p, Rs, 1)
        phase_density = b*(rhoOS + Rs*rhoGS)
    elseif phases[ph] == VaporPhase() && vapoil
        rv_max = table_by_region(sys.rv_max, pvtnum)
        Rv = min(rv(z), rv_max(p))
        b = JutulDarcy.shrinkage(pvt_i, reg, p, Rv, 1)
        phase_density = b*(rhoGS + Rv*rhoOS)
    else
        phase_density = rho_s[ph]*JutulDarcy.shrinkage(pvt_i, reg, p, 1)
    end
    return phase_density
end

function equilibrium_phase_density(p, z, ::Val{ph}, rho::BrineCO2MixingDensities, T_z, fake_state, model, rs, rv, composition, fake_cell_ix, reg) where ph
    pvtnum = only(reg)
    sys = model.system
    rho_s = JutulDarcy.reference_densities(sys)
    phases = JutulDarcy.get_phases(sys)
    disgas = JutulDarcy.has_disgas(sys)
    vapoil = JutulDarcy.has_vapoil(sys)

    if disgas || vapoil
        if JutulDarcy.has_other_phase(sys)
            _, rhoOS, rhoGS = rho_s
        else
            rhoOS, rhoGS = rho_s
        end
    end
    T = T_z(z)
    phase_density = rho.tab(p, T)[ph]
    return phase_density
end

function equilibrium_phase_density(p, z, ::Val{ph}, rho::Union{ThreePhaseCompositionalDensitiesLV, TwoPhaseCompositionalDensities}, T_z, fake_state, model, rs, rv, composition, fake_cell_ix, reg) where ph
    pvtnum = only(reg)
    sys = model.system
    rho_s = JutulDarcy.reference_densities(sys)
    phases = JutulDarcy.get_phases(sys)
    disgas = JutulDarcy.has_disgas(sys)
    vapoil = JutulDarcy.has_vapoil(sys)

    if disgas || vapoil
        if JutulDarcy.has_other_phase(sys)
            _, rhoOS, rhoGS = rho_s
        else
            rhoOS, rhoGS = rho_s
        end
    end
    if phases[ph] == AqueousPhase()
        pvt = compositional_water_table_for_region(rho.immiscible_pvt, pvtnum)
        phase_density = rho_s[ph]*JutulDarcy.shrinkage(pvt, p)
    else
        @assert !ismissing(composition) "Composition must be present for equilibrium calculations for compositional models."
        @assert !ismissing(T_z) "Temperature must be present for equilibrium calculations for compositional models."
        if composition isa COMPVDComposition
            z_i = Vector{Float64}(composition(z, phases[ph]))
        else
            z_i = Vector{Float64}(composition(z))
        end
        T = T_z(z)
        eos = model.system.equation_of_state
        f = MultiComponentFlash.flashed_mixture_2ph(eos, (p = p, T = T, z = z_i))
        rho_l, rho_v = mass_densities(eos, p, T, f)
        if composition isa COMPVDComposition && composition.mode == 1
            sl, sv = phase_saturations(eos, p, T, f)
            phase_density = sl*rho_l + sv*rho_v
        elseif phases[ph] == VaporPhase() || rho_l == 0
            phase_density = rho_v
        else
            phase_density = rho_l
        end
    end
    return phase_density
end

function equilibrium_phase_density(p, z, ::Val{ph}, rho, T_z, fake_state, model, rs, rv, composition, fake_cell_ix, reg) where ph
    sys = model.system
    rho_s = JutulDarcy.reference_densities(sys)
    disgas = JutulDarcy.has_disgas(sys)
    vapoil = JutulDarcy.has_vapoil(sys)

    if disgas || vapoil
        if JutulDarcy.has_other_phase(sys)
            _, rhoOS, rhoGS = rho_s
        else
            rhoOS, rhoGS = rho_s
        end
    end
    rho_val = fake_state[:PhaseMassDensities]
    c = only(fake_cell_ix)
    eltype_pressure = eltype(fake_state[:Pressure])
    T = promote_type(eltype(p), eltype_pressure, eltype(rho_val))
    if !ismissing(T_z)
        T = promote_type(T, eltype(T_z(z)))
    end
    if eltype_pressure != T
        fake_state[:Pressure] = convert.(T, fake_state[:Pressure])
    end
    fake_state[:Pressure][c] = p
    if !ismissing(T_z)
        if eltype(fake_state[:Temperature]) != T
            fake_state[:Temperature] = convert.(T, fake_state[:Temperature])
        end
        fake_state[:Temperature][c] = T_z(z)
    end
    if eltype(rho_val) != T
        fake_state[:PhaseMassDensities] = convert.(T, rho_val)
        rho_val =  fake_state[:PhaseMassDensities]
    end
    Jutul.update_secondary_variable!(rho_val, rho, model, fake_state, fake_cell_ix)
    phase_density = rho_val[ph, c]
    return phase_density
end

function equil_temperature_function(datafile, ereg)
    props = datafile["PROPS"]
    sol = datafile["SOLUTION"]
    if haskey(props, "RTEMP") || haskey(sol, "RTEMP")
        if haskey(props, "RTEMP")
            rtmp = first(props["RTEMP"])
        else
            rtmp = first(sol["RTEMP"])
        end
        temperature = convert_to_si(rtmp, :Celsius)
        return z -> temperature
    end
    T_z = missing
    for section in (props, sol)
        if haskey(section, "TEMPVD") || haskey(section, "RTEMPVD")
            if haskey(section, "TEMPVD")
                table = section["TEMPVD"][ereg]
            else
                table = section["RTEMPVD"][ereg]
            end
            depths = table[:, 1]
            temperatures = convert_to_si.(table[:, 2], :Celsius)
            # TEMPVD extrapolates the temperature gradient outside the tabulated
            # depths (including during hydrostatic initialization).
            T_z = get_1d_interpolator(depths, temperatures; cap_endpoints = false)
        end
    end
    return T_z
end

function parse_state0_equil(model, datafile; normalize = :sum, cell_nz = 1)
    if haskey(datafile["RUNSPEC"], "GASWAT")
        return parse_state0_gas_water_equil(model, datafile; cell_nz = cell_nz)
    end
    sys = model.system
    d = model.data_domain

    has_water = haskey(datafile["RUNSPEC"], "WATER")
    if sys isa CompositionalSystem
        has_oil = has_gas = true
    else
        has_oil = haskey(datafile["RUNSPEC"], "OIL")
        has_gas = haskey(datafile["RUNSPEC"], "GAS")
    end

    is_co2 = haskey(datafile["RUNSPEC"], "JUTUL_CO2BRINE")
    is_single_phase = (has_water + has_oil + has_gas) == 1

    has_sat_reg = haskey(d, :satnum)
    ncells = number_of_cells(d)
    if sys isa CompositionalSystem
        d[:phase_label_factor] = ones(ncells)
    end
    if has_sat_reg
        satnum = d[:satnum]
    else
        satnum = ones(Int, ncells)
    end
    if haskey(d, :pvtnum)
        pvtnum = d[:pvtnum]
    else
        pvtnum = ones(Int, ncells)
    end
    if haskey(d, :eqlnum)
        eqlnum = d[:eqlnum]
    else
        eqlnum = ones(Int, ncells)
    end

    if is_single_phase
        has_pc = false
        pc_functions = missing
        krw_fn = missing
    else
        has_pc = haskey(model.secondary_variables, :CapillaryPressure)
        if has_pc
            pcvar = model.secondary_variables[:CapillaryPressure]
            pc_functions = pcvar.pc
            if has_sat_reg
                @assert !isnothing(pcvar.regions)
                @assert pcvar.regions == satnum
            end
        else
            pc_functions = missing
        end

        if has_water
            kr_var = model.secondary_variables[:RelativePermeabilities]
            if kr_var isa ReservoirRelativePermeabilities
                krw_fn = kr_var.krw
                if has_sat_reg
                    @assert !isnothing(kr_var.regions)
                    @assert kr_var.regions == satnum
                end
            else
                krw_fn = missing
            end
        else
            krw_fn = missing
        end
    end

    init = Dict{Symbol, Any}()
    sol = datafile["SOLUTION"]
    props = datafile["PROPS"]

    G = physical_representation(model.data_domain)
    nc = number_of_cells(G)
    nph = number_of_phases(model.system)
    actnum_ix = G.cell_map
    if isnothing(actnum_ix)
        actnum_ix = 1:nc
    end
    is_blackoil = sys isa StandardBlackOilSystem
    disgas = JutulDarcy.has_disgas(model.system)
    vapoil = JutulDarcy.has_vapoil(model.system)

    equil = sol["EQUIL"]
    nequil = GeoEnergyIO.InputParser.number_of_tables(datafile, :eqlnum)
    npvt = GeoEnergyIO.InputParser.number_of_tables(datafile, :pvtnum)
    nsat = GeoEnergyIO.InputParser.number_of_tables(datafile, :satnum)

    @assert length(equil) == nequil
    inits = []
    inits_cells = []
    for ereg in 1:nequil
        T_z = equil_temperature_function(datafile, ereg)
        eq = equil[ereg]
        cells_eqlnum = findall(isequal(ereg), eqlnum)
        for sreg in 1:nsat
            cells_satnum = findall(isequal(sreg), satnum)
            cells_sat_and_pvt = intersect_sorted(cells_satnum, cells_eqlnum)
            for preg in 1:npvt
                cells_pvtnum = findall(isequal(preg), pvtnum)
                cells = intersect_sorted(cells_pvtnum, cells_sat_and_pvt)
                ncells_reg = length(cells)
                if ncells_reg == 0
                    continue
                end
                actnum_ix_for_reg = actnum_ix[cells]
                datum_depth = eq[1]
                datum_pressure = eq[2]

                woc = eq[3]
                woc_pc = eq[4]
                goc = eq[5]
                goc_pc = eq[6]
                rs_method = eq[7]
                rv_method = eq[8]
                # Contact depths
                s_max = 1.0
                s_min = 0.0

                non_connate = ones(ncells_reg)
                s_max = Vector{Float64}[]
                s_min = Vector{Float64}[]
                if has_pc
                    pc = []
                    for (i, f) in enumerate(pc_functions)
                        f = table_by_region(f, sreg)
                        s, cap = invertible_capillary_table(f)
                        push!(pc, (s = s, pc = cap))
                    end
                else
                    pc = nothing
                end
                if is_single_phase
                    push!(s_min, zeros(ncells_reg))
                    push!(s_max, ones(ncells_reg))
                else
                    if has_water
                        if ismissing(krw_fn)
                            push!(s_min, zeros(ncells_reg))
                            push!(s_max, ones(ncells_reg))
                        else
                            krw = table_by_region(krw_fn, sreg)
                            if haskey(datafile, "PROPS") && haskey(datafile["PROPS"], "SWL")
                                swl = vec(datafile["PROPS"]["SWL"])
                                swcon = swl[actnum_ix_for_reg]
                            else
                                swcon = fill(krw.connate, ncells_reg)
                            end
                            push!(s_min, swcon)
                            push!(s_max, fill(krw.input_s_max, ncells_reg))
                            @. non_connate -= swcon
                        end
                    end
                    if has_oil
                        push!(s_min, zeros(ncells_reg))
                        push!(s_max, non_connate)
                    end
                    if has_gas
                        push!(s_min, zeros(ncells_reg))
                        push!(s_max, non_connate)
                    end
                end

                if nph == 1
                    contacts = Float64[]
                    contacts_pc = Float64[]
                elseif nph == 2
                    if is_co2
                        contacts = (woc, )
                        # TODO: Check sign here. Usually these models are
                        # initialized without CO2.
                        contacts_pc = (woc_pc, )
                    elseif has_oil && has_gas
                        contacts = (goc, )
                        contacts_pc = (goc_pc, )
                    else
                        contacts = (woc, )
                        contacts_pc = (woc_pc, )
                    end
                else
                    contacts = (woc, goc)
                    contacts_pc = (woc_pc, goc_pc)
                end

                if disgas || vapoil
                    rhoGS = map(x -> x[3], datafile["PROPS"]["DENSITY"])
                    rhoOS = map(x -> x[1], datafile["PROPS"]["DENSITY"])

                    # Divide by region density, then multiply by reg 1 density
                    Rs_scale = (rhoGS[1]/rhoGS[preg])*(rhoOS[1]/rhoOS[preg])
                    Rv_scale = 1.0/Rs_scale
                    if disgas
                        if rs_method <= 0
                            rs_max_at_contact = sys.rs_max[preg](datum_pressure)
                            rs = z -> rs_max_at_contact
                        else
                            if haskey(sol, "RSVD")
                                rsvd = sol["RSVD"][ereg]
                                z = rsvd[:, 1]
                                Rs = rsvd[:, 2]
                            else
                                @assert haskey(sol, "PBVD")
                                pbvd = sol["PBVD"][ereg]
                                z = pbvd[:, 1]
                                pb = vec(pbvd[:, 2])
                                Rs = sys.rs_max[preg].(pb)
                            end
                            rs = get_1d_interpolator(z, Rs_scale.*Rs)
                        end
                    else
                        rs = missing
                    end
                    if vapoil
                        if rv_method <= 0
                            rv_max_at_contact = sys.rv_max[preg](datum_pressure)
                            rv = z -> rv_max_at_contact
                        else
                            if haskey(sol, "PDVD")
                                @warn "PDVD not supported for RV initialization, setting to zero."
                                rv = z -> 0.0
                            elseif haskey(sol, "RVVD")
                                rvvd = sol["RVVD"][ereg]
                                z = rvvd[:, 1]
                                Rv = rvvd[:, 2]
                                rv = get_1d_interpolator(z, Rv_scale.*Rv)
                            else
                                # TODO: Should maybe be the pressure at GOC not datum
                                # depth, but that isn't computed at this stage.
                                rv_at_goc = Rv_scale*sys.rv_max[preg](datum_pressure)
                                rv = z -> rv_at_goc
                            end
                        end
                    else
                        rv = missing
                    end
                else
                    rs = rv = missing
                end
                if haskey(props, "COMPVD")
                    composition = compvd_composition_function(props["COMPVD"][ereg], goc; normalize = normalize, mode = eq[10])
                elseif haskey(props, "ZMFVD")
                    ztab = props["ZMFVD"][ereg]
                    N = size(ztab, 2) - 1
                    Sz = SVector{N, Float64}
                    ztab_z = Float64[]
                    ztab_static = Sz[]
                    num_renormalized = 0
                    for row in axes(ztab, 1)
                        mf_i = Sz(ztab[row, 2:end])
                        if maximum(mf_i) > 1.0 || minimum(mf_i) < 0 || !(sum(mf_i) ≈ 1.0)
                            num_renormalized += 1
                        end
                        if normalize == :sum || normalize == true
                            mf_i = mf_i./sum(mf_i)
                        elseif normalize == :clampsum
                            mf_i = clamp.(mf_i, 0.0, 1.0)
                            mf_i = mf_i./sum(mf_i)
                        else
                            @assert normalize == false
                        end
                        z_i = ztab[row, 1]
                        push!(ztab_z, z_i)
                        push!(ztab_static, mf_i)
                    end
                    if num_renormalized > 0 && normalize != false
                        jutul_message("Initialization", "$num_renormalized entries ZMFVD were normalized in equilibriation region $ereg.")
                    end
                    composition = get_1d_interpolator(ztab_z, ztab_static)
                else
                    composition = missing
                end
                if sys isa CompositionalSystem && eq[10] in (2, 3) && !ismissing(composition)
                    phase = ifelse(eq[10] == 3, LiquidPhase(), VaporPhase())
                    if composition isa COMPVDComposition
                        z_contact = composition(goc, phase)
                    else
                        z_contact = composition(goc)
                    end
                    p_contact, x_contact, y_contact = compositional_contact_state(sys.equation_of_state, T_z(goc), z_contact, eq[10])
                    if !(composition isa COMPVDComposition)
                        n = length(z_contact)
                        x = SVector{n}(x_contact)
                        y = SVector{n}(y_contact)
                        liquid = ifelse(eq[10] == 3, composition, depth -> x)
                        vapor = ifelse(eq[10] == 2, composition, depth -> y)
                        composition = COMPVDComposition(vapor, liquid, goc, composition, Int(eq[10]))
                    end
                    if eq[11] == 0
                        datum_depth, datum_pressure = goc, p_contact
                    end
                end
                if sys isa CompositionalSystem && !ismissing(composition)
                    if haskey(props, "FACTLI")
                        factor = props["FACTLI"][ereg]
                    elseif eq[10] == 1 && minimum(d[:cell_centroids][3, cells_eqlnum]) < goc < maximum(d[:cell_centroids][3, cells_eqlnum]) &&
                            !isapprox(composition(minimum(d[:cell_centroids][3, cells_eqlnum])), composition(maximum(d[:cell_centroids][3, cells_eqlnum])))
                        factor = T_z(goc)/li_critical_temperature(sys.equation_of_state, composition(goc))
                        if !(0.7 <= factor <= 1.3)
                            jutul_message("FACTLI", "Computed factor $factor in equilibrium region $ereg is far from one. Check the COMPVD/ZMFVD composition at the gas-oil contact $goc.", color = :yellow)
                        end
                    else
                        factor = 1.0
                    end
                    d[:phase_label_factor][cells] .= factor
                end
                if haskey(props, "SWATINIT")
                    sw = props["SWATINIT"][actnum_ix[cells]]
                    extra_arg = (sw = sw, )
                else
                    extra_arg = NamedTuple()
                end

                subinit = equilibriate_state(
                        model, contacts, datum_depth, datum_pressure;
                        composition = composition,
                        cells = cells,
                        pvtnum = preg,
                        contacts_pc = contacts_pc,
                        s_min = s_min,
                        s_max = s_max,
                        T_z = T_z,
                        rs = rs,
                        rv = rv,
                        pc = pc,
                        cell_nz = cell_nz,
                        output_pressures = true,
                        extra_arg...
                    )
                push!(inits, subinit)
                push!(inits_cells, cells)
            end
        end
    end
    if length(inits) == 1
        init = only(inits)
    else
        # Handle multiple regions by merging each init
        init = Dict{Symbol, Any}()
        nc = number_of_cells(model.domain)
        touched = [false for i in 1:nc]
        for (k, v) in first(inits)
            T_v = eltype(v)
            if v isa AbstractVector
                init[k] = zeros(T_v, nc)
            else
                @assert v isa AbstractMatrix
                init[k] = zeros(T_v, size(v, 1), nc)
            end
        end
        for (subinit, cells) in zip(inits, inits_cells)
            for c in cells
                if touched[c]
                    @warn "Equils overlap for cell $c?"
                end
                touched[c] = true
            end

            for (k, v) in subinit
                fill_subinit!(init[k], cells, v)
            end
        end
        @assert all(touched) "Some cells are not initialized by equil: $(findall(!, touched))"
    end
    if haskey(props, "SWATINIT") && nph > 1 && haskey(model.secondary_variables, :CapillaryPressure)
        sw = props["SWATINIT"][actnum_ix]
        pc = model.secondary_variables[:CapillaryPressure]

        sat = init[:Saturations]
        pcval = zeros(eltype(sat), nph-1, nc)
        update_pc!(pcval, pc, model, sat, 1:nc)
        pressure_eql = init[:EquilibriationPressures]
        pc_scale = ones(eltype(sat), nph-1, nc)
        for i in 1:nc
            sw_i = sw[i]
            pc_actual = pcval[1, i]
            pw = pressure_eql[1, i]
            po = pressure_eql[2, i]
            pc_eql = pw - po
            if abs(pc_actual) ≈ 0.0 || po < pw
                continue
            end
            # p_o + pc_ow = p_w
            # -> p_w - p_o = pc_ow
            pc_scale[1, i] = pc_eql/pc_actual
        end
        model.secondary_variables[:CapillaryPressure] = ScaledCapillaryPressure(pc.pc, regions = pc.regions)
        model.parameters[:CapillaryPressureScaling] = CapillaryPressureScaling()
        model.data_domain[:capillary_pressure_scaling, Cells()] = pc_scale
    end
    delete!(init, :EquilibriationPressures)
    return init
end

function intersect_sorted(a::Vector{T}, b::Vector{T}) where T
    na = length(a)
    nb = length(b)
    c = Vector{T}()
    ptr_a = ptr_b = 1
    while ptr_a <= na && ptr_b <= nb
        a_val = a[ptr_a]
        b_val = b[ptr_b]
        if a_val == b_val
            push!(c, a_val)
            ptr_a += 1
            ptr_b += 1
        elseif a_val < b_val
            ptr_a += 1
        else
            ptr_b += 1
        end
    end
    return c
end

function fill_subinit!(x::Vector, cells, v::Vector)
    @assert length(v) == length(cells)
    for (i, c) in enumerate(cells)
        x[c] = v[i]
    end
end

function fill_subinit!(x::Matrix, cells, v::Matrix)
    @assert size(x, 1) == size(v, 1)
    @assert size(v, 2) == length(cells)
    for (i, c) in enumerate(cells)
        for j in axes(x, 1)
            x[j, c] = v[j, i]
        end
    end
end

function init_reference_pressure(pressures, contacts, kr, active_phase, pc, ref_ix = 2)
    nph, nc = size(kr)
    T = promote_type(eltype(pressures), eltype(contacts), eltype(kr))
    p = zeros(T, nc)
    ϵ = 1e-12
    if ismissing(active_phase)
        for i in eachindex(p)
            p[i] = pressures[ref_ix, i]
            kr_ref = kr[ref_ix, i]
            @assert kr_ref >= -ϵ "Evaluated rel. perm. was $kr_ref for phase reference phase (index $ref_ix)."
            if kr[ref_ix, i] <= ϵ
                for ph in 1:nph
                    if kr[ph, i] > ϵ
                        p[i] = pressures[ph, i] - pc[ph, i]
                    end
                end
            end
        end
    else
        for i in eachindex(p)
            ph = active_phase[i]
            p[i] = pressures[ph, i] - pc[ph, i]
        end
    end
    return p
end

function determine_hydrostatic_pressures(depths, depth, zmin, zmax, contacts, datum_pressure, density_f, contacts_pc, ref_ix = 0)
    T = promote_type(eltype(depths), typeof(depth), typeof(zmin), typeof(zmax), eltype(contacts), typeof(datum_pressure))
    nc = length(depths)
    nph = length(contacts) + 1
    if ref_ix == 0
        ref_ix = min(2, nph)
    end
    I_ref = phase_pressure_depth_table(depth, zmin, zmax, datum_pressure, density_f, ref_ix)
    pressures = zeros(T, nph, nc)
    pos = 1
    for ph in 1:nph
        if ph == ref_ix
            I = I_ref
        else
            contact = contacts[pos]
            datum_pressure_ph = I_ref(contact) + contacts_pc[pos]
            I = phase_pressure_depth_table(contact, zmin, zmax, datum_pressure_ph, density_f, ph)
            pos += 1
        end
        for (i, z) in enumerate(depths)
            pressures[ph, i] = I(z)
        end
    end
    return pressures
end



function phase_pressure_depth_table(depth, zmin, zmax, datum_pressure, density_f, phase; g = Jutul.gravity_constant)
    if zmin > depth
        z_up = Float64[]
        p_up = Float64[]
    else
        z_up, p_up = integrate_phase_density(depth, zmin, datum_pressure, density_f, phase, g = g)
        # Remove top point
        z_up = reverse!(z_up[2:end])
        p_up = reverse!(p_up[2:end])
    end
    if zmax < depth
        z_down = Float64[]
        p_down = Float64[]
    else
        z_down, p_down = integrate_phase_density(depth, zmax, datum_pressure, density_f, phase, g = g)
    end
    z = vcat(z_up, z_down)
    p = vcat(p_up, p_down)
    if eltype(z)<:AbstractFloat
        i = unique(i -> z[i], eachindex(z))
    else
        # Fallback for AD tracing...
        i = eachindex(z)
    end
    return Jutul.LinearInterpolant(z[i], p[i])
end

function integrate_phase_density(z_datum, z_end, p0, density_f, phase; n = 1000, g = Jutul.gravity_constant)
    @assert isfinite(p0) "Pressure at contact must be finite, was $p0"
    z_datum, z_end, p0, g = promote(z_datum, z_end, p0, g)
    T = typeof(p0)
    dz = (z_end - z_datum)/n
    pressure = zeros(T, n+1)
    z = zeros(T, n+1)
    pressure[1] = p0
    z[1] = z_datum

    for i in 2:(n+1)
        p = pressure[i-1]
        depth = z[i-1] + dz
        dens = density_f(p, depth, phase)
        dens = convert(T, dens)
        depth = convert(T, depth)
        pressure[i] = p + dz*dens*g
        if !isfinite(pressure[i])
            error("Equilibriation returned non-finite pressures for density $dens at pressure $p Pa and depth $depth m for node $(i-1).")
        end
        z[i] = depth
    end
    return (z, pressure)
end

function determine_saturations(depths, contacts, pressures;
        ref_ix = 2,
        s_min = missing,
        s_max = missing,
        pc = missing,
        pc_scaling = missing
    )
    nc = length(depths)
    T = promote_type(eltype(depths), eltype(pressures), eltype(contacts))
    nph = length(contacts) + 1
    if !ismissing(s_min)
        for el in s_min
            T = promote_type(T, eltype(el))
        end
    end
    if !ismissing(s_max)
        for el in s_max
            T = promote_type(T, eltype(el))
        end
    end
    if ismissing(s_min)
        s_min = [zeros(T, nc) for i in 1:nph]
    end
    if ismissing(s_max)
        s_max = [ones(T, nc) for i in 1:nph]
    end
    sat = zeros(T, nph, nc)
    sat_pc = zeros(T, nph, nc)
    mobile_phase = fill(ref_ix, nc)
    if isnothing(pc) || ismissing(pc)
        for i in eachindex(depths)
            z = depths[i]
            ph = current_phase_index(z, contacts)
            mobile_phase[i] = ph
            for j in axes(sat, 1)
                is_main = ph == j
                s = is_main*s_max[j][i] + !is_main*s_min[j][i]
                sat[j, i] = s
            end
        end
    else
        offset = 1
        pc_interp = []
        for ph in 1:nph
            if ph != ref_ix
                s, pc_pair = pc[offset]
                pc_max = maximum(pc_pair)
                pc_min = minimum(pc_pair)
                I = get_1d_interpolator(pc_pair, s, constant_dx = false)
                I_pc = get_1d_interpolator(s, pc_pair, constant_dx = false)
                push!(pc_interp, I_pc)
                s_pcmax = s[findfirst(isequal(pc_max), pc_pair)]
                has_pc = norm(pc_pair, 2) > 1e-8
                for i in eachindex(depths)
                    if ismissing(pc_scaling)
                        scale = 1.0
                    else
                        scale = pc_scaling[offset, i]
                    end
                    dp = (pressures[ph, i] - pressures[ref_ix, i])/scale
                    if dp > pc_max
                        s_eff = s_max[ph][i]
                        if has_pc
                            s_eff = min(s_eff, s_pcmax)
                        end
                        mobile_phase[i] = ph
                    elseif dp < pc_min
                        s_eff = s_min[ph][i]
                        # Not clear if this should be the case...
                        # s_eff = max(s_eff, s[1])
                    else
                        s_eff = I(dp)
                    end
                    s_eff = clamp(s_eff, s_min[ph][i], s_max[ph][i])
                    pcval = I_pc(s_eff)
                    T_promoted = promote_type(typeof(s_eff), eltype(sat), typeof(pcval))
                    if T_promoted != eltype(sat)
                        sat = T_promoted.(sat)
                    end
                    if T_promoted != eltype(sat_pc)
                        sat_pc = T_promoted.(sat_pc)
                    end
                    sat[ph, i] = s_eff
                    if !isfinite(I_pc(s_eff))
                        pcval = 0.0
                    end
                    sat_pc[ph, i] = pcval*scale
                end
                offset += 1
            end
        end
        bad_cells = Int[]
        for i in eachindex(depths)
            sat_i = view(sat, :, i)
            sat_tot = sum(sat_i)
            s_fill = 1 - sat_tot
            if s_fill < 0 && nph == 3 && ref_ix == 2
                # Water and gas transition zones overlap and the oil vanishes.
                # Use the gas-water equilibrium instead of the two separate
                # equilibria against the (missing) oil phase.
                scale_w = ismissing(pc_scaling) ? 1.0 : pc_scaling[1, i]
                scale_g = ismissing(pc_scaling) ? 1.0 : pc_scaling[2, i]
                pc_w = sw -> scale_w*pc_interp[1](sw)
                pc_g = sg -> scale_g*pc_interp[2](sg)
                sw = gas_water_equilibrium_saturation(pc_w, pc_g,
                    pressures[3, i] - pressures[1, i],
                    max(s_min[1][i], 1 - s_max[3][i]), min(s_max[1][i], 1 - s_min[3][i]))
                sg = 1 - sw
                sat[1, i] = sw
                sat[2, i] = 0.0
                sat[3, i] = sg
                sat_pc[1, i] = pc_w(sw)
                sat_pc[3, i] = pc_g(sg)
                mobile_phase[i] = ifelse(sg > s_min[3][i], 3, 1)
            elseif s_fill < 0
                push!(bad_cells, i)
                sat[ref_ix, i] = 0.0
                for j in axes(sat, 1)
                    sat[j, i] /= sat_tot
                end
            else
                sat[ref_ix, i] = s_fill
            end
        end
        if length(bad_cells) > 0
            jutul_message("Initialization", "Negative saturation in $(length(bad_cells)) cells for phase $ref_ix. Normalizing.", color = :yellow)
        end
    end
    return (sat, sat_pc, mobile_phase)
end

"""
    invertible_capillary_table(f)

Get saturations and capillary pressures with unique pressures from the
interpolator `f`. Tables are extended with constant values at both ends. Keep the
point where the curve leaves the first constant part, and the point where it
reaches the last one, so that the curve between them is not changed.
"""
function invertible_capillary_table(f)
    s = copy(f.X)
    cap = copy(f.F)
    if s[1] < 0
        s = s[2:end]
        cap = cap[2:end]
    end
    start = findfirst(x -> x != cap[1], cap)
    if !isnothing(start)
        s = s[start-1:end]
        cap = cap[start-1:end]
    end
    ix = unique(i -> cap[i], 1:length(cap))
    return (s[ix], cap[ix])
end

"""
    gas_water_equilibrium_saturation(pc_w, pc_g, dp, sw_min, sw_max)

Find the water saturation where `pc_g(1 - sw) - pc_w(sw) = dp` in a cell with
water and gas, but no oil. Here `pc_w(sw) = p_w - p_o`, `pc_g(sg) = p_g - p_o`
and `dp = p_g - p_w`. The left hand side does not increase with `sw`. The value
is limited to `[sw_min, sw_max]` if there is no solution in that interval.
"""
function gas_water_equilibrium_saturation(pc_w, pc_g, dp, sw_min, sw_max)
    residual(sw) = pc_g(1 - sw) - pc_w(sw) - dp
    lo, hi = sw_min, sw_max
    if lo >= hi || Jutul.value(residual(lo)) <= 0
        return lo
    elseif Jutul.value(residual(hi)) >= 0
        return hi
    end
    # Bisection on values, as the tables can be flat in parts of the interval
    a, b = Jutul.value(lo), Jutul.value(hi)
    for _ in 1:60
        mid = (a + b)/2
        if Jutul.value(residual(mid)) > 0
            a = mid
        else
            b = mid
        end
    end
    sw = (a + b)/2
    # A final Newton update gives the correct derivatives for AD types
    h = 1e-8
    slope = Jutul.value(residual(sw + h) - residual(sw - h))/(2*h)
    if slope < 0
        sw = clamp(sw - residual(sw)/slope, lo, hi)
    end
    return sw
end

function current_phase_index(z, depths; reverse = true)
    n = length(depths)+1
    out = -1
    if reverse
        i = current_phase_index(z, Base.reverse(depths), reverse = false)
        out = n - i + 1
    else
        if z < depths[1]
            out = 1
        elseif z > depths[end]
            out = n
        else
            for (i, d) in enumerate(depths)
                if d >= z
                    out = i
                    break
                end
            end
        end
    end
    @assert out > 0
    return out
end

function swcon_and_swmax_for_cells(model::MultiModel, arg...)
    return swcon_and_swmax_for_cells(model, arg...)
end

function swcon_and_swmax_for_cells(model, cells = 1:number_of_cells(model.domain))
    kr = get_variable(model, :RelativePermeabilities)
    if isnothing(kr)
        nc = length(cells)
        out = (zeros(nc), ones(nc))
    else
        out = swcon_and_swmax_for_cells(model, kr, cells)
    end
    return out
end

function swcon_and_swmax_for_cells(model, kr, cells)
    nc = length(cells)
    swcon = zeros(nc)
    swmax = ones(nc)
    if hasphase(model.system, AqueousPhase())
        rdomain = reservoir_domain(model)
        if hasproperty(kr, :krw)
            krw = kr.krw
            for (i, c) in enumerate(cells)
                sreg = region(kr.regions, c)
                krw_i = table_by_region(krw, sreg)
                swcon[i] = krw_i.connate
                swmax[i] = krw_i.input_s_max
            end
            use_scaling = hasproperty(kr, :scaling) && kr.scaling != NoKrScale()
            if haskey(rdomain, :scaler_w_drainage) && use_scaling
                scaler = rdomain[:scaler_w_drainage]
                T = promote_type(eltype(scaler), eltype(swcon), eltype(swmax))
                swcon = convert(Vector{T}, swcon)
                swmax = convert(Vector{T}, swmax)
                for (i, c) in enumerate(cells)
                    swc = scaler[1, c]
                    swm = scaler[3, c]
                    if !isnan(swc)
                        swcon[i] = swc
                    end
                    if !isnan(swm)
                        swmax[i] = swm
                    end
                end
            end
        end
    end
    return (swcon, swmax)
end

function equilibriate_phase_pressures_and_saturations(model::SimulationModel, depths, depth, contacts, datum_pressure, cells;
        density_function = missing,
        contacts_pc = missing,
        rs = missing,
        rv = missing,
        pc = missing,
        s_min = missing,
        s_max = missing,
        T_z = missing,
        composition = missing,
        satnum = 1,
        pvtnum = 1,
        cell_nz = missing,
        cache = Dict(),
        kwarg...
    )
    sys = model.system
    nph = number_of_phases(sys)
    ref_ix = get_reference_phase_index(model.system)
    length(contacts) == nph-1 || error("Number of contacts must be one less than number of phases, got $(length(contacts)) contacts for $nph phases.")

    if ismissing(satnum)
        satnum = 1
    end
    if ismissing(pc)
        pc_def = get(model.secondary_variables, :CapillaryPressure, nothing)
        if !isnothing(pc_def)
            pc = []
            for (i, f) in enumerate(pc_def.pc)
                f = table_by_region(f, satnum)
                s, cap = invertible_capillary_table(f)
                if length(s) == 1
                    push!(s, s[end])
                    push!(cap, cap[end]+1.0)
                end
                push!(pc, (s = s, pc = cap))
            end
        end
    end
    if ismissing(contacts_pc)
        contacts_pc = zeros(number_of_phases(sys)-1)
    end

    density_function = equil_setup_density_function(density_function, model, pvtnum, T_z, rs, rv, composition)
    # Expand here
    if haskey(model.data_domain, :capillary_pressure_scaling)
        pc_scaling = view(model.data_domain[:capillary_pressure_scaling], :, cells)
    else
        pc_scaling = missing
    end
    is_multipoint = !(ismissing(cell_nz) || cell_nz == 1)
    if is_multipoint
        cell_nz > 1 || error("cell_nz must be greater than 1 for multi-point initialization, got cell_nz=$(cell_nz).")
        # Find top and bottom of the relevant cells
        if haskey(model.data_domain, :min_coordinate)
            min_z_cells = view(model.data_domain[:min_coordinate], 3, cells)
            max_z_cells = view(model.data_domain[:max_coordinate], 3, cells)
        else
            cell_z_bounds = map(c -> cell_node_bounds(model.data_domain, c, 3), cells)
            min_z_cells = map(first, cell_z_bounds)
            max_z_cells = map(last, cell_z_bounds)
        end
        depths, depth_index = discretize_depths(depths, min_z_cells, max_z_cells, cell_nz)
        s_max = [s[depth_index] for s in s_max]
        s_min = [s[depth_index] for s in s_min]
        if !ismissing(pc_scaling)
            pc_scaling = pc_scaling[:, depth_index]
        end
    end
    zmin = minimum(depths) - 1.0
    zmax = maximum(depths) + 1.0

    pressures = determine_hydrostatic_pressures(depths, depth, zmin, zmax, contacts, datum_pressure, density_function, contacts_pc, ref_ix)
    if nph == 1
        s = ones(eltype(pressures), size(pressures))
        pc = zeros(eltype(pressures), size(pressures))
        active_phase = fill(1, length(depths))
    else
        s, pc, active_phase = determine_saturations(depths, contacts, pressures;
            ref_ix = ref_ix,
            pc = pc,
            s_min = s_min,
            s_max = s_max,
            pc_scaling = pc_scaling,
            kwarg...
        )
    end
    if is_multipoint
        nc = length(cells)
        nph = size(s, 1)
        s_new = zeros(eltype(s), nph, nc)
        pc_new = zeros(eltype(pc), nph, nc)
        pressures_new = zeros(eltype(pressures), nph, nc)
        active_phase_new = fill(0, nc)
        for i in eachindex(depth_index)
            idx = depth_index[i]
            for ph in 1:nph
                s_new[ph, idx] += s[ph, i]
                pc_new[ph, idx] += pc[ph, i]
                pressures_new[ph, idx] += pressures[ph, i]
            end
        end
        for i in eachindex(cells)
            for ph in 1:nph
                s_new[ph, i] /= cell_nz
                pc_new[ph, i] /= cell_nz
                pressures_new[ph, i] /= cell_nz
            end
            first_in_new = findfirst(isequal(i), depth_index)
            active_phase_new[i] = active_phase[first_in_new]
        end
        pressures = pressures_new
        s = s_new
        pc = pc_new
        active_phase = active_phase_new
    end
    return (pressures, s, pc, active_phase)
end

function discretize_depths(depths, min_z_cells, max_z_cells, cell_nz)
    T = promote_type(eltype(min_z_cells), eltype(max_z_cells), eltype(depths))
    new_depths = T[]
    depth_index = Int[]
    for i in eachindex(min_z_cells, max_z_cells, depths)
        zmin = min_z_cells[i]
        zmax = max_z_cells[i]
        if zmin > zmax 
            @warn "Cell bounds are invalid for cell index $i: zmin ($zmin) is not less than zmax ($zmax) in multipoint initialization."
        end
        delta = (zmax - zmin)/(cell_nz-1)
        for j in 1:cell_nz
            z = zmin + (j-1)*delta
            push!(new_depths, z)
            push!(depth_index, i)
        end
    end
    return (new_depths, depth_index)
end

function equil_setup_density_function(density_function, model, pvtnum, T_z, rs, rv, composition)
    if !ismissing(density_function)
        return density_function
    end
    rho = model.secondary_variables[:PhaseMassDensities]
    reservoir = reservoir_domain(model)
    sys = model.system
    nph = number_of_phases(sys)

    reg = Int[pvtnum]
    # Set up a mock state for evaluation
    if haskey(reservoir, :pvtnum)
        fake_cell_ix = Int[findfirst(isequal(pvtnum), reservoir[:pvtnum])]
    else
        fake_cell_ix = [1]
    end
    fake_state = JutulStorage()
    fake_state[:Pressure] = [NaN]
    fake_state[:PhaseMassDensities] = zeros(nph, 1)
    fake_state[:Temperature] = [NaN]

    return equil_setup_density_function(rho, T_z, fake_state, model, rs, rv, composition, fake_cell_ix, reg)
end

function equil_setup_density_function(rho, T_z, fake_state, model, rs, rv, composition, fake_cell_ix, reg)
    function F(p, z, ph)
        for_phase(i) = equilibrium_phase_density(p, z, i, rho, T_z, fake_state, model, rs, rv, composition, fake_cell_ix, reg)
        if ph == 1
            return for_phase(Val(1))
        elseif ph == 2
            return for_phase(Val(2))
        elseif ph == 3
            return for_phase(Val(3))
        else
            return for_phase(Val(ph))
        end
    end
    return F
end

include("gas_water.jl")
include("compositional.jl")
