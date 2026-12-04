using JSON

@testset "Actual models retain cumulative metadata across certificate refinement" begin
    P=ProxGradCMOPHM
    @test isdefined(P,:_begin_deadline_run!)
    if isdefined(P,:_begin_deadline_run!)
        now=Ref(UInt64(0)); ledger=P.EvalLedger(deadline_clock_ns=()->now[])
        P._begin_deadline_run!(ledger,Inf;model_cap_seconds=1.5)
        data=L1Model(zeros(1,1),zeros(1,1),ones(1,1),zeros(1),1.0)
        oracle=bits->begin
            now[]+=UInt64(1e9)
            P.interval_scope((C,T)->P._convert_model(data,C),bits)
        end
        baseline=solve_model(data)
        measured=solve_model(nothing;oracle,ledger,time_limit=30.0)
        @test measured.status==baseline.status
        @test measured.gap==baseline.gap
        @test measured.direction.w==baseline.direction.w
        @test P._deadline_metrics(ledger)[:deadline_maxima][:model][:elapsed_seconds]==1.0
        now[]=UInt64(7e9)
        refine_certificate!(measured,128)
        evidence=P._deadline_metrics(ledger)
        @test evidence[:deadline_maxima][:model][:elapsed_seconds]==2.0
        @test evidence[:deadline_maxima][:model][:excess_seconds]==0.5
        @test measured.continuations==1
        @test ledger.counts[:certificate_continuations]==1
    end
end

@testset "Native and BigFloat stage attribution survives disabled heavy traces" begin
    P=ProxGradCMOPHM
    if isdefined(P,:_begin_deadline_run!)
        data=L1Model([1.0 -1.0 0.0; .5 -.25 1.0],fill(.125,2,3),fill(.1,2,3),[.125,-.25],1.0)
        ledger=P.EvalLedger()
        P._begin_deadline_run!(ledger,120.0;model_cap_seconds=30.0)
        r=solve_model(data;ledger)
        @test r.status==:certified
        steps=Set(row[:step] for row in P._deadline_metrics(ledger)[:deadline_overruns] if row[:cap]==:model)
        @test steps ⊇ Set((:model_data,:model_assembly,:highs_assembly,:highs_setup,:highs_run,:certify))
        @test ledger.oracle_trace===nothing
        poly=SupportPolytope(Matrix{Float64}(I,2,2),ones(2),fill(.5,2))
        robust=RobustModel(data.G,data.h,data.z,1.0,fill(poly,3))
        ledger=P.EvalLedger()
        P._begin_deadline_run!(ledger,600.0;model_cap_seconds=120.0)
        try
            r=solve_model(robust;ledger,time_limit=120.0)
            @test r.status==:certified
            steps=Set(row[:step] for row in P._deadline_metrics(ledger)[:deadline_overruns] if row[:cap]==:model)
            @test steps ⊇ Set((:highs_assembly,:highs_setup,:highs_run,:clarabel_assembly,:clarabel_setup,:clarabel_solve,:certify))
            @test ledger.oracle_trace===nothing
            scope=P._begin_deadline_model!(ledger,120.0)
            setprecision(BigFloat,128) do
                precise=P._convert_model(robust,x->BigFloat(x))
                base=P._robust_g(precise,precise.exact_z,128;ledger)
                P._clarabel_compact_candidate(precise,BigFloat.(P._mid.(base)),1e-7,30.0;ledger)
                P._clarabel_support_candidate(poly,BigFloat[2,1],1e-10,30.0;ledger)
                P._clarabel_candidate(P._convert_model(data,x->BigFloat(x)),1e-7,30.0;ledger)
            end
            P._end_deadline_model!(ledger,scope)
            detail=P._deadline_metrics(ledger)[:deadline_overruns]
            @test any(r->r[:backend]==:clarabel_bigfloat && r[:step]==:clarabel_solve,detail)
            @test any(r->r[:backend]==:clarabel_float64 && r[:step]==:clarabel_solve,detail)
            @test any(r->r[:precision]==128 && r[:step]==:clarabel_setup,detail)
        finally
            P._close_support!(ledger)
        end
    end
end

@testset "Bounded cumulative deadline observations do not alter scoped work" begin
    P=ProxGradCMOPHM
    @test isdefined(P,:_begin_deadline_run!)
    if isdefined(P,:_begin_deadline_run!)
        now=Ref(UInt64(0)); ledger=P.EvalLedger(deadline_clock_ns=()->now[])
        P._begin_deadline_run!(ledger,10.0;model_cap_seconds=3.0)
        scope=P._begin_deadline_model!(ledger,2.0)
        now[]=UInt64(2e9)
        @test P._oracle_stage(()->17,ledger,:support,:highs_run)==17
        now[]=UInt64(4e9)
        @test_throws ErrorException P._oracle_stage(ledger,:direction,:clarabel_solve;precision=128) do
            now[]=UInt64(5e9); error("original failure")
        end
        P._end_deadline_model!(ledger,scope)
        evidence=P._deadline_metrics(ledger;checkpoint=:model_failure)
        @test evidence[:deadline_evidence_version]==1
        model=evidence[:deadline_maxima][:model]
        @test model[:cap_seconds]==3.0
        @test model[:allocated_seconds]==2.0
        @test model[:elapsed_seconds]==5.0
        @test model[:excess_seconds]==2.0
        @test model[:backend]==:clarabel_bigfloat
        @test model[:step]==:clarabel_solve
        @test model[:status]==:failed
        @test ledger.oracle_trace===nothing
        @test all(iszero,values(ledger.counts))
        @test length(evidence[:deadline_overruns])<=8
        # A continuation resumes charged model work, excluding idle outer time.
        now[]=UInt64(8e9)
        resumed=P._begin_deadline_model!(ledger,2.0;state=scope.state)
        nested=P._begin_deadline_model!(ledger,1.0)
        now[]=UInt64(9e9)
        P._end_deadline_model!(ledger,nested)
        P._end_deadline_model!(ledger,resumed)
        evidence=P._deadline_metrics(ledger;checkpoint=:continuation)
        @test evidence[:deadline_maxima][:model][:elapsed_seconds]==6.0
        @test evidence[:deadline_maxima][:model][:excess_seconds]==3.0
        now[]=UInt64(12e9)
        evidence=P._deadline_metrics(ledger;checkpoint=:outer_controls)
        @test evidence[:deadline_maxima][:run][:elapsed_seconds]==12.0
        @test evidence[:deadline_maxima][:run][:excess_seconds]==2.0
        @test evidence[:deadline_maxima][:run][:backend]==:host
        @test evidence[:deadline_maxima][:run][:step]==:outer_controls
        bounded_count=length(evidence[:deadline_overruns])
        now[]=UInt64(13e9)
        for _ in 1:100
            P._oracle_stage(()->nothing,ledger,:support,:highs_run)
        end
        @test length(P._deadline_metrics(ledger)[:deadline_overruns])<=bounded_count+1
        unlimited=P.EvalLedger(deadline_clock_ns=()->now[])
        P._begin_deadline_run!(unlimited,Inf;model_cap_seconds=3.0)
        @test P._deadline_metrics(unlimited)[:deadline_maxima][:run][:availability_reason]=="cap disabled"
        @test P._deadline_metrics(unlimited)[:deadline_maxima][:run][:excess_seconds]===nothing
        @test P._deadline_metrics(unlimited)[:deadline_maxima][:model][:excess_seconds]===nothing
        portable=JSON.parse(P._canonical_json(P._deadline_metrics(unlimited)))
        @test portable["deadline_maxima"]["run"]["cap_seconds"]===nothing
        @test portable["deadline_maxima"]["run"]["availability_reason"]=="cap disabled"
    end
end

@testset "Deadline reports preserve actual-copy winners and unavailable evidence" begin
    P=ProxGradCMOPHM
    @test isdefined(P,:experiment_overrun_maxima)
    if isdefined(P,:experiment_overrun_maxima)
        record(cap,excess;backend="highs",step="highs_run")=Dict("cap"=>cap,
            "cap_seconds"=>cap=="model" ? 30.0 : 120.0,"elapsed_seconds"=>(cap=="model" ? 30.0 : 120.0)+excess,
            "excess_seconds"=>excess,"backend"=>backend,"step"=>step,"available"=>true)
        row(copy,excess;phase="timing")=Dict("phase"=>phase,"task_key"=>"task","run_id"=>9,
            "attempt_id"=>7,"session_id"=>"session","group_id"=>"group","group_attempt_id"=>3,
            "copy_index"=>copy,"deadline_evidence_version"=>1,
            "deadline_overruns"=>[record("model",excess),record("run",excess/2;backend="host",step="finish")])
        rows=[row(1,1.0),row(2,8.0),row(3,8.0)]
        maxima=P.experiment_overrun_maxima(rows)
        model=only(filter(r->r["scope"]=="phase" && r["cap"]=="model",maxima))
        @test model["excess_seconds"]==8.0
        @test model["copy_index"]==2
        @test model["run_id"]==9
        @test model["attempt_id"]==7
        @test model["session_id"]=="session"
        @test model["group_attempt_id"]==3
        @test model["backend"]=="highs"
        @test length(maxima)==4
        for phase in ("counting","timing","boundary","initialization","accuracy","stepsize","rate")
            @test all(r->r["phase"]==phase,P.experiment_overrun_maxima([row(1,1.0;phase)]))
        end
        unavailable=P.experiment_overrun_rows(Dict("phase"=>"counting","task_key"=>"unavailable"))
        @test length(unavailable)==2
        @test all(r->r["excess_seconds"]===nothing,unavailable)
        @test all(r->!r["available"] && r["availability_reason"]!==nothing,unavailable)
        @test all(r->r["excess_seconds"]===nothing,P.experiment_overrun_maxima(unavailable))
        for row in (Dict("deadline_overruns"=>nothing,"deadline_maxima"=>nothing),
                Dict("metrics"=>Dict("deadline_overruns"=>nothing,"deadline_maxima"=>nothing)))
            @test all(r->!r["available"],P.experiment_overrun_rows(row))
        end
        zeros=[row(1,0.0),row(2,0.0)]
        zeros[2]["deadline_overruns"][1]["elapsed_seconds"]=20.0
        zeros[1]["deadline_overruns"][1]["elapsed_seconds"]=10.0
        @test only(filter(r->r["scope"]=="phase" && r["cap"]=="model",P.experiment_overrun_maxima(zeros)))["copy_index"]==2
    end
end
