const ER = ProxGradCMOPHM

function report_row(setting; instance="sample", start=1, block="main", status="success", kwargs...)
    row=Dict{String,Any}("task_key"=>"$instance/$start/$setting", "setting"=>setting,
        "instance_key"=>instance,"start_id"=>start,"block"=>block,"phase"=>"counting",
        "status"=>status,"cluster_id"=>instance,"stratum_id"=>"small")
    merge!(row,Dict(string(k)=>v for (k,v) in kwargs))
end

function report_triple(setting,times; instance="sample", status="success", clock_scale=1.0)
    [report_row(setting;instance,status,phase="timing",replicate=k,group_id="group/$instance",
        session_id="session",primary_seconds=t,inclusive_seconds=clock_scale*t)
        for (k,t) in enumerate(times)]
end

@testset "Experiment separated-repeat wins and profiles" begin
    compared=ER.experiment_time_comparison([1.,1.01,1.02],[1.08,1.09,1.1])
    @test compared.direction==:left
    @test compared.right_over_left≈1.09/1.01
    @test ER.experiment_time_comparison([1.,1.,1.],[1.04,1.04,1.04]).direction==:tie
    @test ER.experiment_time_comparison([1.,1.05,1.1],[1.1,1.2,1.3]).direction==:tie
    @test ER.experiment_time_comparison([1.08,1.09,1.1],[1.,1.01,1.02]).direction==:right
    @test ER.experiment_time_comparison([.05,.06,.07],[.1,.11,.12];floor=.2).direction==:tie
    @test_throws ArgumentError ER.experiment_time_comparison([0.,1.,1.],[2.,2.,2.])
    @test_throws ArgumentError ER.experiment_time_comparison([1.,Inf,1.],[2.,2.,2.])
    @test_throws ArgumentError ER.experiment_time_comparison([1.,1.],[2.,2.,2.])
    profile=ER.experiment_profile_ratios(Dict("a"=>2.,"b"=>4.,"c"=>0.),
        Dict("a"=>"success","b"=>"fail_time","c"=>"unavailable"))
    @test profile.eligible==["a","b"]
    @test profile.ratios["a"]==1 && isinf(profile.ratios["b"])
    allfailed=ER.experiment_profile_ratios(Dict("a"=>nothing,"b"=>nothing),
        Dict("a"=>"fail_time","b"=>"fail_maxit"))
    @test allfailed.denominator==1 && allfailed.all_failed
    @test all(isinf,values(allfailed.ratios)) && !any(isnan,values(allfailed.ratios))
    @test isempty(ER.experiment_profile_ratios(Dict("a"=>0),Dict("a"=>"unavailable")).eligible)
    @test ER.experiment_profile_ratios(Dict("a"=>.01,"b"=>.1),
        Dict("a"=>"success","b"=>"success");floor=.2).ratios==Dict("a"=>1.,"b"=>1.)
    @test ER.experiment_metric_kind("model_calls",[report_row("a";model_calls=2)])==:ratio
    @test ER.experiment_metric_kind("model_calls",[report_row("a";model_calls=0)])==:raw
    @test ER.experiment_metric_kind("fallback_solves",[report_row("a";fallback_solves=2)])==:raw
    @test_throws ArgumentError ER.experiment_profile_ratios(Dict("a"=>0),
        Dict("a"=>"success");metric="model_calls")
    pair=(id="comparison",group="controls",left="a",right="b")
    counting=[report_row("a";model_calls=2,fallback_solves=0),
        report_row("b";model_calls=3,fallback_solves=1),
        report_row("a";instance="failed",status="fail_time"),
        report_row("b";instance="failed",status="fail_time"),
        report_row("a";instance="missing",model_calls=2),
        report_row("b";instance="missing",status="unavailable")]
    card=only(ER.experiment_scorecards(counting,[];pairs=[pair],metrics=["model_calls"]))
    @test card["wins"]==1 && card["joint_success"]==1 && card["eligible"]==2
    @test card["median_paired_ratio"]==1.5 && card["chance_level"]===nothing
    raw=only(ER.experiment_scorecards(counting[1:2],[];pairs=[pair],metrics=["fallback_solves"]))
    @test raw["metric_kind"]=="raw" && raw["raw_pairs"][1]["left"]==0
    exact=only(ER.experiment_scorecards([report_row("a";model_calls=Int64(2)^53+1),
        report_row("b";model_calls=Int64(2)^53+2)],[];pairs=[pair],metrics=["model_calls"]))
    @test exact["wins"]==1 && exact["ties"]==0
    profiles=ER.experiment_profile_rows(counting,[];pair,metric="model_calls")
    @test length(profiles)==6
    @test count(r->r["all_failed"],profiles)==2
    @test count(r->r["status"]=="unavailable" && r["ratio"]===nothing,profiles)==1
end

@testset "Experiment immutable selections and complete timing groups" begin
    pairs=[(id="comparison",group="controls",left="a",right="b")]
    timing=vcat(report_triple("a",[1.,1.01,1.02]),report_triple("b",[1.08,1.09,1.1]))
    counting=[report_row("a";primary_seconds=1.),report_row("b";primary_seconds=1.1)]
    close=ER.experiment_close_calls(counting,timing;pairs)
    @test length(close.tasks)==2 && length(close.cases)==1
    @test Set(r["setting"] for r in close.tasks)==Set(["a","b"])
    @test all(r["phase"]=="accuracy" && r["gap_rel"]==1e-4 for r in close.tasks)
    @test all(r["phase"]=="counting" for r in counting)
    @test length(ER.experiment_close_calls(counting,timing;pairs,fixed=close.tasks).tasks)==0
    @test length(ER.experiment_close_calls(counting,timing;pairs,floor=2.).tasks)==0
    timecard=only(ER.experiment_scorecards(counting,timing;pairs,metrics=["primary_seconds"]))
    @test timecard["wins"]==1 && occursin("5%",timecard["chance_level"])
    @test only(ER.experiment_scorecards(counting,timing;pairs,metrics=["inclusive_seconds"],floor=2.))["ties"]==1
    incomplete=ER.experiment_timing_summary(timing[1:2])
    @test only(incomplete)["valid"]==false
    mixed=deepcopy(timing[1:3]); mixed[3]["session_id"]="other"
    @test only(ER.experiment_timing_summary(mixed))["valid"]==false
    point=Dict("s"=>[0.],"z"=>[0.])
    failed=report_row("b";status="fail_time",tolerance=1e-6,iterations=4,
        certificate_iterate=4,certificate_current=true,certificate_point=point,x_final=point,
        crit_lower=0.,crit_upper=2e-6)
    statusclose=ER.experiment_close_calls([counting[1],failed],[];pairs)
    @test length(statusclose.tasks)==2
    failed["certificate_iterate"]=3
    stale=ER.experiment_close_calls([counting[1],failed],[];pairs)
    @test isempty(stale.tasks) && length(stale.unclassified)==1
    boundary=[report_row("a";start=2,inclusive_seconds=85.),
        report_row("a";start=1,inclusive_seconds=100.),
        report_row("a";instance="r",block="robust",start=2,inclusive_seconds=425.9),
        report_row("a";instance="r2",block="robust",start=2,inclusive_seconds=426.),
        report_row("a";instance="f",start=2,status="fail_time")]
    @test length(ER.experiment_boundary_work(boundary))==3
    auditrow=report_row("a";iterations=1,model_calls=2,model_solves=2,f_evals_scalar=3,
        grad_evals=2,g_evals=3,fallback_solves=0)
    @test ER.experiment_accuracy_audit(auditrow,deepcopy(auditrow))["classification"]=="confirmed"
    changed=deepcopy(auditrow); changed["fallback_solves"]=1
    @test ER.experiment_accuracy_audit(auditrow,changed)["classification"]=="unresolved"
end

@testset "Experiment paired cluster aggregates" begin
    rows=[Dict("block"=>"main","cluster_id"=>"first","stratum_id"=>"small",
        "left"=>1.,"right"=>2.,"left_status"=>"success","right_status"=>"success"),
        Dict("block"=>"main","cluster_id"=>"first","stratum_id"=>"small",
        "left"=>2.,"right"=>4.,"left_status"=>"success","right_status"=>"success"),
        Dict("block"=>"main","cluster_id"=>"second","stratum_id"=>"small",
        "left"=>4.,"right"=>4.,"left_status"=>"success","right_status"=>"success"),
        Dict("block"=>"main","cluster_id"=>"second","stratum_id"=>"small",
        "left"=>nothing,"right"=>2.,"left_status"=>"fail_time","right_status"=>"success",
        "left_cap"=>120.)]
    a=ER.experiment_aggregate(rows;bootstrap=100,seed=32)
    b=ER.experiment_aggregate(rows;bootstrap=100,seed=32)
    @test a["geometric_mean"]≈cbrt(4.)
    @test a["ratio_of_totals"]≈10/7
    @test a["joint_success"]==3 && a["excluded"]==1 && a["eligible"]==4
    @test a["bootstrap_values"]==b["bootstrap_values"]
    @test a["clusters"]==2 && a["bootstrap_resamples"]==100
    sensitivity=ER.experiment_aggregate(rows;bootstrap=10,cap_sensitivity=true)
    @test sensitivity["analysis"]=="counterfactual_failure_cap_costs"
    @test occursin("Wall caps are inclusive",sensitivity["failure_cost_qualification"])
    @test occursin("not a lower bound",sensitivity["failure_cost_qualification"])
    @test sensitivity["joint_success"]==3 && sensitivity["used"]==4
    @test_throws ArgumentError ER.experiment_aggregate(rows;metric="g_evals",cap_sensitivity=true)
    pooled=Dict{String,Any}[]
    for block in ("main","extension","c1","robust","cauchy"), draw in ("one","two")
        push!(pooled,Dict("block"=>block,"cluster_id"=>"$block/$draw",
            "pooled_cluster_id"=>block in ("main","c1") ? "shared/$draw" : "$block/$draw",
            "stratum_id"=>"small","left"=>1.,"right"=>draw=="one" ? 1. : 4.,
            "left_status"=>"success","right_status"=>"success"))
    end
    p=ER.experiment_aggregate(pooled;bootstrap=50,pooled=true,seed=8)
    @test p["geometric_mean"]≈2.
    @test p["clusters"]==8
    @test all(length(v)==5 for v in p["bootstrap_block_values"])
    @test all(v["main"]==v["c1"] for v in p["bootstrap_block_values"])
    @test p["block_weights"]==Dict(b=>.2 for b in ("main","extension","c1","robust","cauchy"))
    shared=[Dict("block"=>"cauchy","cluster_id"=>draw,"stratum_id"=>"small",
        "left"=>1.,"right"=>ratio,"left_status"=>"success","right_status"=>"success")
        for draw in ("one","two") for ratio in (.25,4.)]
    kept=ER.experiment_aggregate(shared;bootstrap=30)
    @test all(==(1.),kept["bootstrap_values"])
    failed=deepcopy(rows[4:4]); failed[1]["right_status"]="fail_time"
    empty=ER.experiment_aggregate(failed;bootstrap=5)
    @test empty["eligible"]==1 && empty["joint_success"]==0 && empty["interval_95"]===nothing
    @test length(collect(ER.experiment_bootstrap_rows(a)))==100
end

@testset "Experiment exact audit evidence and streaming schemas" begin
    point=Dict("s"=>[0.],"z"=>[0.])
    row=report_row("a";iterations=1,tolerance=1e-6,gap_abs=1e-8,gap_rel=0.,
        certificate_current=true,certificate_iterate=1,certificate_point=point,x_final=point,
        crit_lower=0.,crit_upper=0.,assessment_skips=1)
    models=[Dict("status"=>"certified","phase"=>"assessment","k"=>1,
        "beta"=>1.,"lower"=>0.,"upper"=>0.,"gap"=>0.)]
    skip=[Dict{String,Any}("k"=>0,"beta"=>.5,"upper"=>-2.,"lower"=>2.,"tolerance"=>1e-6)]
    audited=ER.experiment_audit(row;models,skips=skip)
    @test audited["success"]["status"]=="valid"
    @test audited["certificates"]["status"]=="valid"
    @test audited["skips"]["status"]=="valid"
    normalized=vcat([merge(m,Dict("kind"=>"model_problem","copy_index"=>1)) for m in models],
        [Dict("kind"=>"support_event","copy_index"=>1,"status"=>"certified","lower"=>100.),
         Dict("kind"=>"model_problem","copy_index"=>2,"status"=>"certified","lower"=>100.)])
    @test ER.experiment_audit(row;models=normalized)["success"]["status"]=="valid"
    inexact=deepcopy(skip); inexact[1]["lower"]="2.000000000000000000001"
    @test ER.experiment_audit(row;skips=inexact)["skips"]["status"]=="invalid"
    @test ER.experiment_audit(row)["success"]["status"]=="unavailable"
    row["certificate_current"]=false
    @test ER.experiment_audit(row;models)["success"]["status"]=="invalid"
    row["setting"]="regularization"; row["method"]="regularization"
    row["iterations"]=1
    rational=Dict("type"=>"rational","numerator"=>"1","denominator"=>"10")
    @test ER.experiment_audit(row;histories=[Dict("status"=>"accepted","k"=>0,
        "tr_ratio"=>[.1,.1])])["trust_ratio"]["status"]=="valid"
    @test ER.experiment_audit(row;histories=[Dict("status"=>"accepted","k"=>0,
        "tr_ratio"=>[rational,rational])])["trust_ratio"]["status"]=="invalid"
    @test ER.experiment_audit(row;histories=[])["trust_ratio"]["status"]=="unavailable"
    @test ER.experiment_audit(row;histories=[Dict("status"=>"accepted",
        "tr_ratio"=>[.1,.2])])["trust_ratio"]["status"]=="unavailable"
    row["setting"]="lipschitz"; row["method"]="lipschitz"; row["m"]=1
    row["liu_l"]=rational
    @test ER.experiment_audit(row;histories=[Dict("status"=>"accepted","k"=>0,
        "Lhat"=>[[0.,rational]])])["observed_bound"]["status"]=="invalid"
    shares=ER.experiment_time_shares(Dict("inclusive_seconds"=>3.,"primary_seconds"=>2.,
        "time_assess"=>1.,"time_certify"=>.5,"time_fallback"=>.3))
    @test shares["assessment_seconds"]+shares["certification_seconds"]+shares["production_rest_seconds"]==3.
    @test shares["fallback_seconds"]==.3
    rate=report_row("explicit_n1_spectral";phase="rate",gap_abs=1e-10,gap_rel=.01,
        rate_completion="resource_or_numerical_termination",status="fail_maxsolves")
    history=[IterRecord(0,2,.1,Dict{Symbol,Any}(:status=>:accepted,:beta=>2.,
        :theta_lower=>-2.,:theta_upper=>-1.99)),
        IterRecord(1,2,.2,Dict{Symbol,Any}(:status=>:terminal,:beta=>1.,
        :theta_lower=>-1.,:theta_upper=>-1.))]
    native=[Dict("phase"=>"native","status"=>"certified","k"=>0,"beta"=>2.,
        "lower"=>-2.,"upper"=>-1.99,"gap"=>.01),
        Dict("phase"=>"native","status"=>"certified","k"=>1,"beta"=>1.,
        "lower"=>-1.,"upper"=>-1.,"gap"=>0.)]
    bands=collect(ER.experiment_rate_rows(rate,history;models=native,constants=Dict("beta_upper"=>1e4)))
    @test bands[1]["native_beta"]==2. && bands[1]["native_gap"]==.01
    @test bands[1]["reference_theta_lower"]===nothing
    @test bands[2]["reference_theta_lower"]==-1.
    @test all(b["solver_status"]=="fail_maxsolves" && b["beta_upper"]==1e4 for b in bands)
    io=IOBuffer()
    n=ER.experiment_write_csv(io,:statuses,(report_row("a";status="fail_time") for _ in 1:2))
    @test n==2
    csv=String(take!(io))
    @test occursin("task_key",csv) && count(==('\n'),csv)==3
    aliases=IOBuffer()
    ER.experiment_write_csv(aliases,:experiments,[report_row("a";fallback_calls=2,
        continuation_calls=3,maximum_precision=256,coordinate_retries=1,coordinate_retry_accepts=1)])
    exported=only(collect(ER.CSV.File(IOBuffer(take!(aliases)))))
    @test exported.fallback_solves==2 && exported.continuation_solves==3 && exported.max_precision==256
    @test exported.candidate_retries==1 && exported.candidate_retry_accepted==1
    @test Set((:scorecards,:profiles,:statuses,:aggregates,:bootstrap,:calls,:times,
        :time_shares,:boundary_changes,:accuracy_audit,:rate,:experiments))⊆Set(keys(ER.experiment_report_schemas()))
end
