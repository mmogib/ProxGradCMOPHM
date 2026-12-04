@testset "Resource normalization preserves actual-copy winners and disabled caps" begin
    P=ProxGradCMOPHM
    spec=Dict("block"=>"main","d"=>2,"q"=>2,"m"=>2,"base_id"=>0,"starts"=>1)
    copy_record(copy,excess)=Dict("copy_index"=>copy,"status"=>"fail_time",
        "deadline_evidence_version"=>1,"deadline_overruns"=>[
            Dict("cap"=>cap,"backend"=>"highs","step"=>"highs_run","available"=>true,
                "cap_seconds"=>cap=="model" ? 30.0 : 120.0,
                "elapsed_seconds"=>(cap=="model" ? 30.0 : 120.0)+excess,
                "excess_seconds"=>excess) for cap in ("model","run")])
    task=P._experiment_task(spec,"explicit_n1_spectral",:rate;rate_mode=true,copies=2)
    task["ordinal"]=1
    calls=Ref(0); point=ProductPoint(zeros(2),zeros(2))
    fake=(prob,x;config,track)->begin
        calls[]+=1
        model=copy_record(calls[],calls[]==1 ? 1.0 : 8.0)["deadline_overruns"][1]
        metrics=Dict{Symbol,Any}(:deadline_evidence_version=>1,:deadline_overruns=>[model],
            :deadline_maxima=>Dict(:run=>P._deadline_unavailable(:run,"cap disabled";seconds=Inf)))
        make_result(converged=false,iterations=0,f_evals=0,cpu_time=.01,x=x,
            flag=:fail_maxit,metrics=metrics)
    end
    measured=P.experiment_measure(fake,nothing,point,P2Config(time_limit=Inf);copies=2)
    @test [item.error for item in measured.results]==[nothing,nothing]
    parts=P._experiment_result_parts(measured,task)
    @test parts.summary["deadline_maxima"]["model"]["copy_index"]==2
    @test parts.summary["deadline_maxima"]["model"]["excess_seconds"]==8.0
    @test all(haskey(copy,"deadline_overruns") for copy in parts.copies)
    @test !any(w->get(w,"name",nothing)=="deadline_overruns",parts.witnesses)
    @test parts.copies[1]["deadline_maxima"]["run"]["cap_seconds"]===nothing
    portable=P.JSON.parse(P._canonical_json(parts.copies))
    disabled=[copy["deadline_maxima"]["run"] for copy in portable]
    @test length(disabled)==2
    @test all(r->r["cap_seconds"]===nothing && r["excess_seconds"]===nothing && !r["available"],disabled)
    @test all(r->r["availability_reason"]=="cap disabled",disabled)
end
