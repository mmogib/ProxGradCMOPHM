@testset "Benchmark command scope and resumable execution" begin
    P=ProxGradCMOPHM
    precision_fixture=make_result(converged=false,iterations=1,f_evals=1,cpu_time=0.0,
        x=nothing,flag=:fail_time,history=[IterRecord(0,1,0.0,Dict{Symbol,Any}(:control_precision=>1024))],
        metrics=Dict(:support_calls_detail=>[Dict(:precision=>512)],:trial_records=>[Dict(:precision=>256)]))
    @test P._experiment_maximum_precision(precision_fixture)==1024
    spec=Dict("block"=>"main","d"=>2,"q"=>2,"m"=>2,"base_id"=>1,"starts"=>1)
    tasks=experiment_work(:counting;records=[spec])[1:3]
    for (i,t) in enumerate(tasks); t["ordinal"]=i; end
    calls=Ref(0); reads=Ref(0)
    loader=t->begin reads[]+=1; (nothing,ProductPoint(zeros(2),zeros(2))) end
    function fake(problem,point;config,track)
        calls[]+=1
        make_result(converged=true,iterations=0,f_evals=2,cpu_time=.01,x=point,flag=:success,
            metrics=Dict(:model_solves=>1,:model_calls=>1,:f_evals_scalar=>2,
                :grad_evals=>2,:g_evals=>2,:time_inclusive=>.01,:time_assess=>0.0,
                :time_certify=>0.0,:assessment_skips=>0))
    end
    mktempdir() do dir
        db=P.experiment_open_store(joinpath(dir,"test.db");fingerprint=Dict("fixture"=>1))
        try
            session=P.experiment_start_session!(db,Dict("fixture"=>true))
            first_run=P.experiment_execute!(db,tasks,session;loader,solve_fn=fake,limit=1)
            @test first_run.completed==1 && calls[]==1
            second_run=P.experiment_execute!(db,tasks,session;loader,solve_fn=fake)
            @test second_run.completed==2 && calls[]==3
            third=P.experiment_execute!(db,tasks,session;loader,solve_fn=fake)
            @test third.completed==0 && calls[]==3
            @test length(collect(P.experiment_selected_summaries(db)))==3
            @test all(!haskey(r,"model_calls_detail") for r in P.experiment_selected_summaries(db))
            counting=[merge(copy(t),Dict("outer_seconds"=>2.0)) for t in experiment_work(:counting;records=[spec])]
            timed=experiment_work(:timing;records=[spec],counting)
            before=calls[]
            prepared=P.experiment_execute!(db,timed,session;loader,solve_fn=fake,limit=1,discard_first=true)
            @test prepared.completed==1
            @test calls[]==before+15
            condition=[r for r in P.experiment_selected_summaries(db) if startswith(r["phase"],"conditioning_")]
            @test length(condition)==14
            @test all(r["excluded_from_reported_timings"] for r in condition)
            @test isempty(collect(P.experiment_selected_summaries(db;phase=:timing)))
        finally
            P.experiment_close_store!(db)
        end
    end
end

@testset "Successful copies are checked even inside a failed timing batch" begin
    P=ProxGradCMOPHM
    spec=Dict("block"=>"main","d"=>2,"q"=>2,"m"=>2,"base_id"=>1,"starts"=>1)
    task=P._experiment_task(spec,"explicit_n0_fixed",:timing;copies=3,group_key="mixed")
    task["ordinal"]=1
    point=ProductPoint(zeros(2),zeros(2))
    result(flag,n)=make_result(converged=flag==:success,iterations=0,f_evals=n,
        cpu_time=.001,x=point,flag=flag,metrics=Dict(:model_calls=>n,:time_assess=>0.0))
    empty_counts=P._experiment_counter_summary(result(:success,0))
    @test get(empty_counts,"coordinate_retries",nothing)===0
    @test get(empty_counts,"coordinate_retry_accepts",nothing)===0
    @test get(empty_counts,"g_lp_refinements",nothing)===0
    @test get(empty_counts,"assessment_skips",nothing)===0
    baseline=merge(P._experiment_task(spec,"explicit_n0_fixed",:counting),
        P._experiment_counter_summary(result(:success,2)),Dict("status"=>"success"))
    calls=Ref(0)
    function fake(problem,x;kwargs...)
        calls[]+=1
        result(calls[]==1 ? :fail_time : :success,calls[])
    end
    mktempdir() do dir
        db=P.experiment_open_store(joinpath(dir,"mixed.db");fingerprint="mixed")
        try
            session=P.experiment_start_session!(db,Dict())
            P.experiment_execute!(db,[task],session;loader=t->(nothing,point),solve_fn=fake,counting=[baseline],io=devnull)
            row=only(collect(P.experiment_selected_summaries(db)))
            @test row["status"]=="fail_time"
            @test row["successful_copies"]==2 && row["counting_checked_copies"]==2
            @test row["copies_reproduce_counts"]==false
            @test row["counting_counts_match"]==false
            copies=collect(P.experiment_children(db,:copies;run_id=row["run_id"]))
            @test [r["counting_counts_match"] for r in copies]==[nothing,true,false]
            measured=P.experiment_measure((args...;kwargs...)->result(:success,7),nothing,point,P2Config())
            parts=P._experiment_result_parts(measured,task)
            P._experiment_compare_counting!(parts,measured,merge(baseline,Dict("status"=>"fail_time")))
            @test parts.summary["counting_counts_match"]===nothing
            @test parts.summary["counting_checked_copies"]==0
        finally
            P.experiment_close_store!(db)
        end
    end
end
