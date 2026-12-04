# Run the paper's Problem 1; resume committed terminal outcomes.
include(joinpath(@__DIR__,"..","analysis","EuclideanBenchmark.jl"))
using .EuclideanBenchmark
using ProxGradCMOPHM

function main(args=ARGS)
    options=EuclideanBenchmark.run_args(args)
    if options===nothing
        println("Usage: julia --threads=1 --project=. scripts/run_problem1.jl --database=results/numerics.sqlite")
        return
    end
    logpath,tee,_=setup_logging("run_problem1";logdir=joinpath(dirname(abspath(options["database"])),"logs"))
    try
        EuclideanBenchmark.run_euclidean(options["database"];io=tee)
    finally
        teardown_logging(tee,logpath)
    end
end
if abspath(PROGRAM_FILE)==abspath(@__FILE__)
    main()
end
