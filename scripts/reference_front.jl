# Build a certified reference front from stored SD inputs, in separate storage.
# julia --threads=1 --project=. scripts/reference_front.jl --database=numerics.sqlite --output=reference/sd
include(joinpath(@__DIR__,"..","analysis","SDFront.jl"))
using .SDFront
using ProxGradCMOPHM

function main(args=ARGS)
    options=SDFront.sd_front_args(args)
    if options===nothing
        println("Usage: julia --threads=1 --project=. scripts/reference_front.jl --database=numerics.sqlite --output=reference/sd [--target-points=1000 --max-points=10000 --gap-abs=1e-7 --time-limit=30]")
        println("       julia --threads=1 --project=. scripts/reference_front.jl --summary --output=reference/sd")
        return
    end
    if options["summary"]
        # A summary is entirely read-only, including logging: no log files are created.
        SDFront.JSON.print(stdout,SDFront.sd_front_summary(options["output"]),2)
        println()
        return
    end
    logpath,tee,_=setup_logging("sd_front";logdir=joinpath(abspath(options["output"]),"logs"))
    try
        result=SDFront.build_sd_front(options["database"],options["output"];
            target_points=options["target_points"],max_points=options["max_points"],
            gap_abs=options["gap_abs"],time_limit=options["time_limit"],io=tee)
        println(tee,"Reference JSON: ",joinpath(abspath(options["output"]),"front.json"))
        println(tee,"Largest consecutive objective gaps: ",join(result["max_successive_gaps"],", "))
        for method in sort!(collect(keys(result["excess_by_method"])))
            r=result["excess_by_method"][method]
            println(tee,method,": n=",r["count"],", absolute median/max=",r["absolute_median"],"/",r["absolute_max"],
                ", relative median/max=",r["relative_median"],"/",r["relative_max"])
        end
    finally
        teardown_logging(tee,logpath)
    end
end

if abspath(PROGRAM_FILE)==abspath(@__FILE__)
    main()
end
