module JutulDarcyRunHYPRE

import HYPRE
import JutulDarcy
using JutulDarcyRun: run_cli

function (@main)(args)
    return run_cli(args, "jdrun-hypre", :default)
end
julia_main()::Cint = main(ARGS)

precompile(main, (Vector{String},))

end
