# Run the paper's Problem 2; resume committed terminal outcomes.
include(joinpath(@__DIR__,"..","analysis","Problem2Benchmark.jl"))
using .Problem2Benchmark
using ProxGradCMOPHM

function main(args=ARGS)
    options=Problem2Benchmark.run_args(args)
    if options===nothing
        println("Usage: julia --threads=1 --project=. scripts/run_problem2.jl --database=results/numerics.sqlite")
        return
    end
    logpath,tee,_=setup_logging("run_problem2";logdir=joinpath(dirname(abspath(options["database"])),"logs"))
    try
        Problem2Benchmark.run_problem2(options["database"];io=tee)
    finally
        teardown_logging(tee,logpath)
    end
end
if abspath(PROGRAM_FILE)==abspath(@__FILE__)
    main()
end
