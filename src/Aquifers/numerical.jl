function set_numerical_aquifer_multipliers!(values, aquifers)
    if !isnothing(aquifers)
        for aquifer in Base.values(aquifers), parameters in aquifer.aquifer_cells
            values[parameters.cell] = 1.0
        end
    end
    return values
end

function set_numerical_aquifer_properties!(perm, poro, satnum, pvtnum, extra_data, aquifers)
    isnothing(aquifers) && return
    nc = length(poro)
    for (id, aquifer) in pairs(aquifers), parameters in aquifer.aquifer_cells
        cell = parameters.cell
        @assert cell <= nc "Numerical aquifer with id $id exceeds number of cells $nc in mesh. Possible failure in aquifer processing."
        satnum[cell] = parameters.satnum
        pvtnum[cell] = parameters.pvtnum
        perm[:, cell] .= parameters.permeability
        poro[cell] = parameters.porosity
    end
    if haskey(extra_data, :net_to_gross)
        set_numerical_aquifer_multipliers!(extra_data[:net_to_gross], aquifers)
    end
    return nothing
end

function set_numerical_aquifer_geometry!(domain, aquifers)
    isnothing(aquifers) && return domain
    domain[:numerical_aquifers, nothing] = aquifers
    volumes = domain[:volumes]
    centroids = domain[:cell_centroids]
    for aquifer in values(aquifers), parameters in aquifer.aquifer_cells
        cell = parameters.cell
        volumes[cell] = parameters.area*parameters.length
        centroids[3, cell] = parameters.depth
    end
    return domain
end

function initialize_numerical_aquifers!(init, rmodel, aquifers)
    p = init[:Pressure]
    sys = rmodel.system
    if haskey(init, :OverallMoleFractions)
        # Compositional
        pos = find_water_component(sys)
        if isnothing(pos)
            jutul_message("Did not find water component for aquifers, will not change composition", color = :yellow)
        else
            z = init[:OverallMoleFractions]
            for (id, aquifer) in pairs(aquifers)
                cells = map(x -> x.cell, aquifer.aquifer_cells)
                n_hc = size(z, 1)
                if pos <= n_hc
                    @. z[:, cells] = 0.0
                    @. z[pos, cells] = 1.0
                else
                    # Water is a separate phase, just put some species.
                    @. z[:, cells] = 1.0/n_hc
                end
            end
        end
    elseif haskey(init, :ImmiscibleSaturation)
        # Black-oil
        sw = init[:ImmiscibleSaturation]
        for (id, aquifer) in pairs(aquifers)
            cells = map(x -> x.cell, aquifer.aquifer_cells)
            sw[cells] .= 1.0
        end
    elseif haskey(init, :Saturations)
        # Immiscible model
        ix = findfirst(isequal(AqueousPhase()), get_phases(sys))
        if !isnothing(ix)
            s = init[:Saturations]
            for (id, aquifer) in pairs(aquifers)
                cells = map(x -> x.cell, aquifer.aquifer_cells)
                s[:, cells] .= 0.0
                s[ix, cells] .= 1.0
            end
        end
    end

    for (id, aquifer) in pairs(aquifers)
        for aqprm in aquifer.aquifer_cells
            cell = aqprm.cell
            pa = aqprm.pressure
            if isfinite(pa) && pa > DEFAULT_MINIMUM_PRESSURE
                p[cell] = pa
            end
        end
    end
    return init
end

function set_aquifer_transmissibilities!(T, mesh, perm, ntg, aquifers, cell_centroids, bnd_centroids, bnd_neighbors, bnd_areas)
    num_aquifer_faces = 0
    # Connections to the reservoir
    for (aq_id, aquifer) in pairs(aquifers)
        aqprm = aquifer.aquifer_cells[1]
        aquifer_cell = aqprm.cell
        R = aqprm.length/2.0
        for (bface, face, opt, tmult) in zip(
                aquifer.boundary_faces,
                aquifer.added_faces,
                aquifer.trans_option,
                aquifer.boundary_transmult
            )
            area_reservoir = bnd_areas[bface]
            reservoir_cell = bnd_neighbors[bface]
            dist = norm(bnd_centroids[bface] - cell_centroids[reservoir_cell])
            num_aquifer_faces += 1
            is_vertical = mesh_entity_has_tag(mesh, BoundaryFaces(), :orientation, :vertical, bface)

            if mesh_entity_has_tag(mesh, BoundaryFaces(), :ijk_orientation, :j, bface)
                dir = 2
            elseif mesh_entity_has_tag(mesh, BoundaryFaces(), :ijk_orientation, :k, bface)
                dir = 3
            else
                dir = 1
            end
            if is_vertical
                ntg_face = ntg[reservoir_cell]
            else
                ntg_face = 1.0
            end
            T_reservoir = perm[dir, reservoir_cell]*area_reservoir*ntg_face/dist

            if opt == 0
                area_aquifer = aqprm.area
            else
                @assert opt == 1 "Option for aquifer transmissibility expected to be 1 or 0, was $opt"
                area_aquifer = area_reservoir
            end
            T_aquifer = area_aquifer*aqprm.permeability/R
            effective_trans = tmult/(1.0/T_reservoir + 1.0/T_aquifer)
            if isfinite(effective_trans)
                T[face] = effective_trans
            else
                @error "Non-finite aquifer transmissibility for numerical aquifer $aq_id, setting to zero" T_aquifer T_reservoir aqprm
                T[face] = 0.0
            end
        end
    end
    # Aquifer internal connections
    for (aq_id, aquifer) in pairs(aquifers)
        aqprms = aquifer.aquifer_cells
        @assert length(aquifer.aquifer_faces) == length(aqprms)-1
        for (i, face) in enumerate(aquifer.aquifer_faces)
            num_aquifer_faces += 1
            curr = aqprms[i]
            next = aqprms[i+1]
            T_c = curr.area*curr.permeability/(curr.length/2.0)
            T_n = next.area*next.permeability/(next.length/2.0)
            T[face] = 1.0/(1.0/T_c + 1.0/T_n)
        end
    end
    return (T, num_aquifer_faces)
end
