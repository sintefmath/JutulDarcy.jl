function write_summary_csv(result, folder)
    values = result.summary["VALUES"]
    field = sort!(collect(pairs(values["FIELD"])); by = first)
    write_csv_table(joinpath(folder, "FIELD.csv"), result.time, field)

    wells = values["WELLS"]
    names = sort!(collect(keys(wells)))
    keywords = sort!(collect(Set(keyword for well in names for keyword in keys(wells[well]))))
    blanks = fill("", length(result.time))
    for keyword in keywords
        columns = [well => get(wells[well], keyword, blanks) for well in names]
        write_csv_table(joinpath(folder, keyword * ".csv"), result.time, columns)
    end

    groups = ["$keyword:$group" => samples
        for (group, series) in values["GROUP"] for (keyword, samples) in series]
    if !isempty(groups)
        sort!(groups; by = first)
        write_csv_table(joinpath(folder, "GROUP.csv"), result.time, groups)
    end
    return nothing
end

function write_csv_table(path, time, columns)
    for (name, samples) in columns
        length(samples) == length(time) || throw(ArgumentError("CSV series $name in $path has a different length than the time axis"))
    end
    return open(path, "w") do io
        writedlm(io, (["time_seconds"; first.(columns)],), ',')
        # Iterate by row without materializing a matrix or a zip of every well column.
        rows = (Iterators.flatten(((t,), (last(column)[i] for column in columns))) for (i, t) in enumerate(time))
        writedlm(io, rows, ',')
    end
end
