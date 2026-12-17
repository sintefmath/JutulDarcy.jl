function publish_output(result, case, scratch, output_dir, name, args)
    standard = mkdir(joinpath(scratch, "standard"))
    # Stage all formats before replacing any previous output.
    write_standard_output(result, case, joinpath(standard, "CASE"); unified = true)
    files = [(joinpath(standard, file), joinpath(output_dir, name * splitext(file)[2]))
        for file in readdir(standard)]
    formats = ["unified Eclipse"]
    if args[:csv]
        write_summary_csv(result, mkdir(joinpath(scratch, "CSV")))
        push!(formats, "CSV")
    end
    if args[:vtk]
        vtk_files = write_vtk_output(result, case, standard, name)
        # Publish the collection only after the files it references are in place.
        sort!(vtk_files; by = path -> endswith(path, ".pvd"))
        for source in vtk_files
            push!(files, (source, joinpath(output_dir, basename(source))))
        end
        push!(formats, "VTK")
    end
    mkpidlock(joinpath(output_dir, ".jdrun.lock"); stale_age = 60) do
        for (_, path) in files
            isdir(path) && throw(ArgumentError("Output file path is a directory: $path"))
        end
        csv_path = joinpath(output_dir, "CSV")
        if args[:csv] && ispath(csv_path) && !isdir(csv_path)
            throw(ArgumentError("CSV output path is not a directory: $csv_path"))
        end
        for (source, path) in files
            Base.Filesystem.rename(source, path)
        end
        if args[:csv]
            replace_csv_directory(scratch, csv_path)
        end
    end
    if args[:print_wells]
        result.wells()
    end
    if args[:info_level] >= 0
        jutul_message("Output", "Wrote $(join(formats, ", ")) output to $output_dir")
    end
    return nothing
end

function replace_csv_directory(scratch, destination)
    previous = joinpath(scratch, "previous-csv")
    if isdir(destination)
        Base.Filesystem.rename(destination, previous)
    end
    try
        Base.Filesystem.rename(joinpath(scratch, "CSV"), destination)
    catch
        isdir(previous) && Base.Filesystem.rename(previous, destination)
        rethrow()
    end
    return nothing
end

function write_vtk_output(result, case, folder, name)
    @eval import WriteVTK
    mesh = physical_representation(JutulDarcy.reservoir_domain(case))
    files = Base.invokelatest(export_mesh_vtu, mesh, name * ".pvd"; folder, cell_data = result.states)
    collection = joinpath(folder, name * ".pvd")

    # Jutul numbers the collection entries by state index. Use elapsed seconds.
    with_elapsed_time(index) = string(result.time[Int(parse(Float64, index))])
    contents = replace(read(collection, String), r"(?<=\btimestep=\")[^\"]+" => with_elapsed_time)
    write(collection, contents)
    return files
end
