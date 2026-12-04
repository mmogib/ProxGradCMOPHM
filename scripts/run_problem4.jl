# Run Problem 4 with the SQP-GS local model solver; resume committed outcomes.
include(joinpath(@__DIR__,"..","analysis","SPDSQPBenchmark.jl"))
using .SPDSQPBenchmark
using ProxGradCMOPHM

function main(args=ARGS)
    options=SPDSQPBenchmark.run_args(args)
    if options===nothing
        println("Usage: julia --threads=1 --project=. scripts/run_problem4.jl --database=results/numerics.sqlite")
        return
    end
    logpath,tee,_=setup_logging("problem4";logdir=joinpath(dirname(abspath(options["database"])),"logs"))
    try
        SPDSQPBenchmark.run_spd(options["database"];io=tee)
    finally
        teardown_logging(tee,logpath)
    end
end
if abspath(PROGRAM_FILE)==abspath(@__FILE__)
    main()
end
