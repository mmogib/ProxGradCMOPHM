using JSON

@testset "Certificate timers count only the outermost scope" begin
    P=ProxGradCMOPHM
    clock=Ref(UInt64(0))
    ledger=P.EvalLedger(timer_clock_ns=()->clock[])
    P._begin_certificate_timing!(ledger)
    clock[]=10
    P._begin_certificate_timing!(ledger)
    clock[]=30
    P._end_certificate_timing!(ledger)
    @test ledger.certify_depth==1
    @test ledger.certify_seconds==0.0
    clock[]=50
    P._end_certificate_timing!(ledger)
    @test ledger.certify_depth==0
    @test ledger.certify_seconds≈50e-9
    clock[]=70
    P._begin_certificate_timing!(ledger)
    clock[]=90
    P._end_certificate_timing!(ledger)
    @test ledger.certify_seconds≈70e-9
    @test P._begin_certificate_timing!(nothing)===nothing
    @test P._end_certificate_timing!(nothing)===nothing
    @test_throws ArgumentError P._end_certificate_timing!(ledger)
end

@testset "Model events retain disjoint certification attribution" begin
    P=ProxGradCMOPHM
    clock=Ref(UInt64(0))
    ledger=P.EvalLedger(timer_clock_ns=()->clock[])
    row=P._begin_model_call!(ledger;event=:fallback)
    clock[]=10
    P._begin_certificate_timing!(ledger)
    clock[]=20
    P._begin_certificate_timing!(ledger)
    clock[]=40
    P._end_certificate_timing!(ledger)
    clock[]=50
    P._end_certificate_timing!(ledger)
    clock[]=100
    P._finalize_model_event!(row)
    @test row[:elapsed]≈100e-9
    @test row[:certify_seconds]≈40e-9
    @test row[:elapsed]-row[:certify_seconds]≈60e-9
    @test row[:status]==:failed
    @test all(!startswith(string(key),"_") for key in keys(row))
    @test all(!(value isa P.EvalLedger) && !(value isa Function) for value in values(row))
    @test JSON.parse(P._canonical_json(row))["certify_seconds"]≈40e-9
    saved=deepcopy(row)
    clock[]=200
    P._finalize_model_event!(row)
    @test row==saved

    # Starting the next sequential event closes an earlier unfinalized one.
    first=P._begin_model_call!(ledger;event=:fallback)
    clock[]=210; P._begin_certificate_timing!(ledger)
    clock[]=230; P._end_certificate_timing!(ledger)
    clock[]=250
    second=P._begin_model_call!(ledger;event=:continuation)
    @test first[:certify_seconds]≈20e-9
    @test first[:elapsed]≈50e-9
    clock[]=260; P._begin_certificate_timing!(ledger)
    clock[]=290; P._end_certificate_timing!(ledger)
    clock[]=300; P._finalize_model_event!(second)
    @test second[:certify_seconds]≈30e-9
    @test sum(event[:certify_seconds] for event in ledger.model_events)≈ledger.certify_seconds
    @test all(all(!startswith(string(key),"_") for key in keys(event)) for event in ledger.model_events)
end

@testset "Actual certificate exceptions release timing state and model references" begin
    P=ProxGradCMOPHM
    clock=Ref(UInt64(0))
    ledger=P.EvalLedger(timer_clock_ns=()->clock[],penalty_hook=(phase,z)->begin
        clock[]+=UInt64(30)
        error("injected certificate oracle failure")
    end)
    model=L1Model(ones(1,1),zeros(1,1),ones(1,1),zeros(1),1.0)
    row=P._begin_model_call!(ledger)
    @test_throws ErrorException begin
        try
            certify_direction(model,ProductDirection(zeros(1),zeros(1)),[1//1];ledger)
        finally
            P._finalize_model_event!(row)
        end
    end
    @test ledger.certify_depth==0
    @test ledger.certify_seconds≈30e-9
    @test row[:certify_seconds]≈30e-9
    @test row[:elapsed]≈30e-9
    @test all(!startswith(string(key),"_") for key in keys(row))
    @test JSON.parse(P._canonical_json(row))["status"]=="failed"
    # An exception must not leave subsequent successful certificates nested.
    ledger.penalty_hook=nothing
    clock[]=50
    P._begin_certificate_timing!(ledger)
    clock[]=70
    P._end_certificate_timing!(ledger)
    @test ledger.certify_seconds≈50e-9
end

@testset "Every certificate implementation shares the nesting timer" begin
    P=ProxGradCMOPHM
    tick=Ref(UInt64(0))
    ledger=P.EvalLedger(timer_clock_ns=()->(tick[]+=UInt64(10)))
    poly=SupportPolytope(zeros(0,1),ones(1),Float64[])
    l1=L1Model(ones(1,1),zeros(1,1),ones(1,1),zeros(1),1.0)
    robust=RobustModel(ones(1,1),zeros(1,1),zeros(1),1.0,[poly])
    P._begin_certificate_timing!(ledger)
    try
        certify_direction(l1,ProductDirection(zeros(1),zeros(1)),[1//1];ledger)
        P.certify_support(poly,[1.0],[1.0],[1.0,0.0];ledger)
        certify_direction(robust,ProductDirection(zeros(1),zeros(1)),[1//1];ledger,witness=[zeros(1)])
        @test ledger.certify_depth==1
        @test ledger.certify_seconds==0.0
    finally
        P._end_certificate_timing!(ledger)
        P._close_support!(ledger)
    end
    @test ledger.certify_depth==0
    @test ledger.certify_seconds≈10e-9
end
