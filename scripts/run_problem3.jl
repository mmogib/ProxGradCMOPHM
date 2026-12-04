# Run the paper's Problem 3; resume committed terminal outcomes.
include(joinpath(@__DIR__,"..","analysis","PlaneBenchmark.jl"))
using .PlaneBenchmark
using ProxGradCMOPHM

function main(args=ARGS)
    options=PlaneBenchmark.run_args(args)
    if options===nothing
        println("Usage: julia --threads=1 --project=. scripts/run_problem3.jl --database=results/numerics.sqlite")
        return
    end
    logpath,tee,_=setup_logging("run_problem3";logdir=joinpath(dirname(abspath(options["database"])),"logs"))
    try
        PlaneBenchmark.run_plane(options["database"];io=tee)
    finally
        teardown_logging(tee,logpath)
    end
end
if abspath(PROGRAM_FILE)==abspath(@__FILE__)
    main()
end
