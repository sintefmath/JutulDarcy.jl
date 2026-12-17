module JutulDarcyRunKA

import JutulDarcy
using JutulDarcy.JutulDarcyRun: run_cli

function (@main)(args)
    return run_cli(args, "jdrun-ka", :ka)
end
julia_main()::Cint = main(ARGS)

precompile(main, (Vector{String},))

end
