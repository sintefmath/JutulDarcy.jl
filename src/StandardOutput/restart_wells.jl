function restart_well_records(case, dims, cell_map)
    case.model isa MultiModel || return nothing
    wells = [(String(name), unique(well.perforations.reservoir))
        for (name, well) in get_model_wells(case)
        if hasproperty(well, :perforations) && !isempty(well.perforations.reservoir)]
    isempty(wells) && return nothing

    logical_cells = CartesianIndices(dims)
    nwells = length(wells)
    max_connections = maximum(length(cells) for (_, cells) in wells)
    # Eclipse restart widths for IWEL, ZWEL and ICON used by OPM Flow.
    iwel = zeros(Int32, 155, nwells)
    zwel = fill("", 3, nwells)
    icon = zeros(Int32, 26, max_connections, nwells)
    for (w, (name, cells)) in enumerate(wells)
        ijk = logical_cells[cell_map[cells]]
        i, j, _ = Tuple(first(ijk))
        first_k, last_k = extrema(cell -> cell[3], ijk)
        iwel[1:5, w] .= (i, j, first_k, last_k, length(ijk))
        zwel[1, w] = name
        for (connection, cell) in enumerate(ijk)
            icon[1:4, connection, w] .= (connection, Tuple(cell)...)
        end
    end

    # INTEHEAD positions for NWELLS, NCWMAX, NIWELZ, NZWELZ and NICONZ.
    dimensions = (nwells, max_connections, size(iwel, 1), size(zwel, 1), size(icon, 1))
    records = (BinaryKeyword("IWEL", iwel), BinaryKeyword("ZWEL", zwel), BinaryKeyword("ICON", icon))
    return (; dimensions, records)
end
