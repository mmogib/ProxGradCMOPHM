# One small deterministic Problem 2 solve with the paper's standard tolerances.
using ProxGradCMOPHM
using LinearAlgebra

function main(args=ARGS)
    isempty(args) || args in (["--help"],["-h"]) || throw(ArgumentError("smoke test accepts only --help"))
    if !isempty(args)
        println("Usage: julia --threads=1 --project=. scripts/smoke_test.jl")
        return true
    end
    BLAS.set_num_threads(1)
    runtime_guard()
    logpath,tee,_=setup_logging("smoke_test")
    try
        p=generate_instance(;block=:main,d=2,q=2,m=2,base_id=0)
        x=first(generate_starts(p))
        result=solve_p2(p,x;config=P2Config(;control=:N0,initialization=:G0,
            inner_time_limit=30.,time_limit=120.),track=true)
        passed=result.converged && get(result.metrics,:g_evals_at_rejected_trials,-1)==0
        println(tee,"Smoke test: ",passed ? "passed" : "failed","; status=",result.flag,
            "; iterations=",result.iterations)
        passed
    finally
        teardown_logging(tee,logpath)
    end
end
if abspath(PROGRAM_FILE)==abspath(@__FILE__)
    exit(main() ? 0 : 1)
end
