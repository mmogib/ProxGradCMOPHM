@testset "Injected method clocks never mix with the observer wall clock" begin
    P=ProxGradCMOPHM
    prob=P2Problem(:main,2,2,1,[zeros(2,3)],fill(1/3,3,1),[2.0],
        fill(big(0)//big(1),2,1),fill(.1,2,1),nothing,0.0,1.0,:squared,1.0,Dict{String,Any}())
    point=ProductPoint(zeros(2),[1.0,0.0])
    result=solve_p2(prob,point;config=P2Config(maxiter=1),clock=()->UInt64(0))
    evidence=result.metrics[:deadline_maxima][:run]
    @test evidence[:elapsed_seconds]==0.0
    @test evidence[:excess_seconds]==0.0
    @test evidence[:backend]==:host
    @test all(row[:backend]==:host for row in result.metrics[:deadline_overruns] if row[:cap]==:run)
    @test isdefined(P,:_ExperimentEngineClock)
    if isdefined(P,:_ExperimentEngineClock)
        calls=Ref(0); clock=()->(calls[]+=1;UInt64(3))
        wrapped=P._ExperimentEngineClock(clock,UInt64(1))
        @test wrapped()==UInt64(1)
        @test calls[]==0
        @test wrapped()==UInt64(3)
        @test calls[]==1
        @test P._deadline_clock_origin(wrapped,UInt64(1))===nothing
        real=P._ExperimentEngineClock(time_ns,UInt64(1))
        @test P._deadline_clock_origin(real,UInt64(1))==UInt64(1)
    end
end

@testset "Deadline observations never consume certificate or model-event clocks" begin
    P=ProxGradCMOPHM
    ticks=Ref(UInt64(0));deadline=Ref(UInt64(0))
    @test hasfield(P.EvalLedger,:deadline_clock_ns)
    if hasfield(P.EvalLedger,:deadline_clock_ns)
        ledger=P.EvalLedger(timer_clock_ns=()->(ticks[]+=UInt64(10)),
            deadline_clock_ns=()->deadline[])
        P._begin_deadline_run!(ledger,120.0;model_cap_seconds=2.0)
        scope=P._begin_deadline_model!(ledger,2.0)
        event=P._begin_model_call!(ledger)
        P._begin_certificate_timing!(ledger)
        P._oracle_stage(ledger,:direction,:certify) do
            deadline[]=UInt64(3e9)
            nothing
        end
        P._end_certificate_timing!(ledger)
        P._finalize_model_event!(event)
        P._end_deadline_model!(ledger,scope)
        evidence=P._deadline_metrics(ledger)
        @test ticks[]==UInt64(40)
        @test ledger.certify_seconds≈10e-9
        @test event[:elapsed]≈30e-9
        @test event[:certify_seconds]≈10e-9
        @test evidence[:deadline_maxima][:model][:elapsed_seconds]==3.0
        @test evidence[:deadline_maxima][:model][:excess_seconds]==1.0
    end
end
