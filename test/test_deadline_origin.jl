@testset "Deadline observers include work since the original model budget origin" begin
    P=ProxGradCMOPHM
    now=Ref(UInt64(5e9));ledger=P.EvalLedger(deadline_clock_ns=()->now[])
    P._begin_deadline_run!(ledger,120.0;model_cap_seconds=3.0,started_ns=UInt64(0))
    scope=nothing
    @test try
        scope=P._begin_deadline_model!(ledger,3.0;started_ns=UInt64(1e9))
        true
    catch
        false
    end
    if scope!==nothing
        P._end_deadline_model!(ledger,scope)
        maximum=P._deadline_metrics(ledger)[:deadline_maxima][:model]
        @test maximum[:elapsed_seconds]==4.0
        @test maximum[:excess_seconds]==1.0
        # Resuming uses only new work plus the original charged interval.
        now[]=UInt64(10e9)
        resumed=P._begin_deadline_model!(ledger,3.0;state=scope.state,started_ns=UInt64(9e9))
        P._end_deadline_model!(ledger,resumed)
        @test P._deadline_metrics(ledger)[:deadline_maxima][:model][:elapsed_seconds]==5.0
        @test P._deadline_metrics(ledger)[:deadline_maxima][:model][:excess_seconds]==2.0
    end
end

@testset "Robust initial support never adds an injected clock prefix to wall observations" begin
    P=ProxGradCMOPHM
    poly=SupportPolytope([1.0 1.0],fill(.1,2),[.05])
    prob=P2Problem(:robust,2,2,1,[zeros(2,3)],fill(1/3,3,1),[2.0],
        fill(big(0)//big(1),2,1),zeros(2,1),nothing,0.0,1.0,:squared,1.0,Dict{String,Any}(),[poly])
    now=Ref(UInt64(0))
    hook=(phase,z)->(phase==:model_base && (now[]=UInt64(100e9)))
    result=solve_p2(prob,ProductPoint(zeros(2),[1.0,-.5]);
        config=P2Config(beta=2.0,maxiter=0,time_limit=Inf,inner_time_limit=120.0),
        clock=()->now[],penalty_hook=hook)
    @test now[]==UInt64(100e9)
    native=[row for row in result.metrics[:deadline_overruns] if row[:cap]==:model &&
        get(row,:model_phase,nothing)==:native]
    @test !isempty(native)
    @test all(row[:clock_scope]==:monotonic_wall for row in native)
    @test maximum(row[:elapsed_seconds] for row in native)<100.0
end
