# Run the paper's trial-step initializations; resume committed terminal outcomes.
include(joinpath(@__DIR__,"..","analysis","P2Initializations.jl"))
using .P2Initializations
using ProxGradCMOPHM

function main(args=ARGS)
    options=P2Initializations.run_args(args)
    if options===nothing
        println("Usage: julia --threads=1 --project=. scripts/run_initializations.jl --database=results/numerics.sqlite")
        return
    end
    logpath,tee,_=setup_logging("run_initializations";logdir=joinpath(dirname(abspath(options["database"])),"logs"))
    try
        P2Initializations.run_initializations(options["database"];io=tee)
    finally
        teardown_logging(tee,logpath)
    end
end
if abspath(PROGRAM_FILE)==abspath(@__FILE__)
    main()
end
