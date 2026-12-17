module JutulDarcyRunMPI

import HYPRE
import MPI
import PartitionedArrays
import JutulDarcy
using JutulDarcy.JutulDarcyRun: run_cli

function (@main)(args)
    return run_cli(args, "jdrun-mpi", :mpi)
end
julia_main()::Cint = main(ARGS)

precompile(main, (Vector{String},))

end
