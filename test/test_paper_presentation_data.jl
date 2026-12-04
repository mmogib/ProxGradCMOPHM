using Test

function ppd_fixture(; problem="P1", block="sd", instance=block, start=1,
        setting="explicit_n3_fixed", status="success", cost=2, iterations=2,
        rejected=1, rejected_g=3, seconds=cost, initialization="G0")
    counters=Dict{String,Any}("g_evals"=>cost)
    rejected===nothing || (counters["rejected_trials"]=rejected)
    rejected_g===nothing || (counters["g_evals_rejected_trials"]=rejected_g)
    Dict{String,Any}("problem"=>problem,"block"=>block,"instance_key"=>instance,
        "start_id"=>start,"setting"=>setting,"method"=>"core","initialization"=>initialization,
        "status"=>status,"primary_seconds"=>Float64(seconds),"iterations"=>iterations,
        "counters"=>counters,"times"=>Dict{String,Any}())
end

@testset "Paper presentation data API" begin
    for name in (:paper_presentation_profiles,:paper_failures,:paper_mechanisms,
            :paper_support_comparisons,:paper_hypervolume,:paper_hypervolume_reference,:paper_front_hypervolumes)
        @test isdefined(NumericsResults,name)
    end
end

if isdefined(NumericsResults,:paper_support_comparisons)
@testset "Support-function ratios retain the robust G0 catalog and separate failure cohorts" begin
    robust(;kwargs...)=ppd_fixture(;problem="P2",block="robust",kwargs...)
    rows=[robust(start=1,cost=2,seconds=5),
        robust(start=1,setting="objective_n3_fixed",cost=8,seconds=10),
        robust(start=2,cost=4,seconds=8),
        robust(start=2,setting="objective_n3_fixed",cost=36,seconds=32),
        robust(start=3,status="fail_time"),
        robust(start=3,setting="objective_n3_fixed"),
        robust(start=4),
        robust(start=4,setting="objective_n3_fixed",status="fail_inner_time"),
        robust(start=5,status="fail_inner_certificate"),
        robust(start=6,setting="objective_n3_fixed",status="fail_time"),
        robust(start=7,cost=0,seconds=0),
        robust(start=7,setting="objective_n3_fixed",cost=4,seconds=1),
        robust(start=8,cost=2,seconds=3),
        robust(start=8,setting="objective_n3_fixed",cost=8,seconds=6),
        robust(start=1,setting="explicit_n3_spectral",cost=10,seconds=4),
        robust(start=1,setting="objective_n3_spectral",cost=5,seconds=12),
        robust(start=2,setting="explicit_n3_spectral"),
        robust(start=2,setting="objective_n3_spectral",status="fail_time"),
        robust(start=3,setting="explicit_n3_spectral",status="fail_maxit"),
        robust(start=3,setting="objective_n3_spectral",status="fail_inner_time")]
    delete!(rows[13]["counters"],"g_evals")
    inventory=[Dict{String,Any}("problem"=>"P2","block"=>"robust",
        "instance_key"=>"robust","start_id"=>start) for start in 1:9]
    noise=[ppd_fixture(problem=problem,block=block,instance="other",cost=1000)
        for (problem,block) in (("P1","robust"),("P3","robust"),("P4","robust"),
            ("P2","main"),("P2","c1"),("P2","cauchy"),("P2","extension"))]
    append!(noise,[robust(start=1,initialization=init,cost=1000) for init in ("G1","G2")])
    append!(noise,[robust(start=10,initialization=init,cost=1000) for init in ("G1","G2")])
    source=deepcopy(rows); catalog=deepcopy(inventory)
    result=NumericsResults.paper_support_comparisons([rows;noise];inventory=[inventory;noise])
    @test length(result)==2
    fixed=only(filter(r->r["beta_rule"]=="fixed",result))
    spectral=only(filter(r->r["beta_rule"]=="spectral",result))
    @test fixed["eligible"]==spectral["eligible"]==9
    @test fixed["ours"]=="explicit_n3_fixed" && fixed["competitor"]=="objective_n3_fixed"
    @test fixed["ours_success"]==fixed["competitor_success"]==5
    @test fixed["ours_failures"]==Dict("fail_time"=>1,"fail_inner_certificate"=>1)
    @test fixed["competitor_failures"]==Dict("fail_inner_time"=>1,"fail_time"=>1)
    @test fixed["ours_missing"]==fixed["competitor_missing"]==2
    @test fixed["ours_success"]+sum(values(fixed["ours_failures"]))+fixed["ours_missing"]==9
    @test fixed["competitor_success"]+sum(values(fixed["competitor_failures"]))+fixed["competitor_missing"]==9
    g=fixed["g_ratio"]; t=fixed["time_ratio"]
    @test g["geomean"]≈6 && g["median"]==6.5
    @test t["geomean"]≈16^(1/3) && t["median"]==2
    @test g["metric"]=="g_evals" && t["metric"]=="primary_seconds"
    @test g["n_used"]==2 && g["excluded"]==7 && g["missing_cost"]==1
    @test t["n_used"]==3 && t["excluded"]==6 && t["missing_cost"]==0
    @test g["zero_denominator"]==t["zero_denominator"]==1
    @test g["missing_run"]==t["missing_run"]==3
    @test g["failed"]==t["failed"]==2
    expected=NumericsResults.paper_statistics(rows;inventory)["savings"]
    for item in result, (name,metric) in (("g_ratio","g_evals"),("time_ratio","primary_seconds"))
        @test item[name]==only(filter(r->r["ours"]==item["ours"] &&
            r["competitor"]==item["competitor"] && r["metric"]==metric,expected))
    end
    @test spectral["ours"]=="explicit_n3_spectral" && spectral["competitor"]=="objective_n3_spectral"
    @test spectral["ours_success"]==2 && spectral["competitor_success"]==1
    @test spectral["ours_failures"]==Dict("fail_maxit"=>1)
    @test spectral["competitor_failures"]==Dict("fail_time"=>1,"fail_inner_time"=>1)
    @test spectral["ours_missing"]==spectral["competitor_missing"]==6
    @test spectral["g_ratio"]["geomean"]≈.5
    @test spectral["time_ratio"]["geomean"]≈3
    @test spectral["g_ratio"]["n_used"]==1 && spectral["g_ratio"]["excluded"]==8
    @test spectral["g_ratio"]["failed"]==2 && spectral["g_ratio"]["missing_run"]==6
    @test all(r->r["eligible"]==8,NumericsResults.paper_support_comparisons([rows;noise]))
    @test rows==source && inventory==catalog
    @test isempty(NumericsResults.paper_support_comparisons(noise))
    @test isempty(NumericsResults.paper_support_comparisons(rows;inventory=noise))
end

@testset "Support-function empty observations and zero costs preserve exclusions" begin
    robust(;kwargs...)=ppd_fixture(;problem="P2",block="robust",kwargs...)
    inventory=[Dict("problem"=>"P2","block"=>"robust","instance_key"=>"robust","start_id"=>1)]
    empty=NumericsResults.paper_support_comparisons(Dict{String,Any}[];inventory)
    @test length(empty)==2
    @test all(r->r["eligible"]==r["ours_missing"]==r["competitor_missing"]==1,empty)
    @test all(r->r["ours_success"]==r["competitor_success"]==0,empty)
    @test all(r->isempty(r["ours_failures"]) && isempty(r["competitor_failures"]),empty)
    @test all(r->r["g_ratio"]["n_used"]==0 && r["g_ratio"]["excluded"]==1 &&
        r["g_ratio"]["missing_run"]==1 && r["g_ratio"]["geomean"]===nothing,empty)
    @test isempty(NumericsResults.paper_support_comparisons(Dict{String,Any}[]))
    zero=[robust(cost=0,seconds=0),robust(setting="objective_n3_fixed",cost=0,seconds=0)]
    fixed=only(filter(r->r["beta_rule"]=="fixed",NumericsResults.paper_support_comparisons(zero)))
    for metric in ("g_ratio","time_ratio")
        @test fixed[metric]["n_used"]==0 && fixed[metric]["excluded"]==1
        @test fixed[metric]["zero_denominator"]==1 && fixed[metric]["geomean"]===nothing
    end
    @test fixed["ours_success"]==fixed["competitor_success"]==1
    @test isempty(fixed["ours_failures"]) && isempty(fixed["competitor_failures"])
    zero[1]["counters"]["g_evals"]=2;zero[1]["primary_seconds"]=3
    numerator=only(filter(r->r["beta_rule"]=="fixed",NumericsResults.paper_support_comparisons(zero)))
    @test numerator["g_ratio"]["geomean"]==numerator["time_ratio"]["geomean"]==0
    @test numerator["g_ratio"]["n_used"]==numerator["time_ratio"]["n_used"]==1
    @test_throws ErrorException NumericsResults.paper_support_comparisons([zero;zero[1]])
end
end

if all(name->isdefined(NumericsResults,name),(:paper_presentation_profiles,:paper_failures,
        :paper_mechanisms,:paper_hypervolume,:paper_hypervolume_reference,:paper_front_hypervolumes))

@testset "Displayed populations recompute profile denominators" begin
    rows=[ppd_fixture(setting="explicit_n0_fixed",cost=1),
        ppd_fixture(setting="explicit_n3_fixed",cost=4),
        ppd_fixture(setting="explicit_n3_spectral",cost=8),
        ppd_fixture(setting="objective_n3_fixed",cost=1),
        ppd_fixture(setting="parameter_fixed",cost=.5),
        ppd_fixture(problem="P2",block="main",setting="explicit_n0_fixed",cost=10),
        ppd_fixture(problem="P2",block="main",setting="explicit_n3_fixed",cost=20),
        ppd_fixture(problem="P2",block="main",setting="objective_n3_fixed",cost=1),
        ppd_fixture(problem="P2",block="c1",setting="explicit_n3_fixed",cost=5)]
    inventory=[ppd_fixture(),ppd_fixture(problem="P1",start=2),
        ppd_fixture(problem="P2",block="main"),ppd_fixture(problem="P2",block="c1")]
    result=NumericsResults.paper_presentation_profiles(rows;inventory)
    compare=only(filter(p->p["group"]=="P1" && p["metric"]=="g_evals",result["comparison_profiles"]))
    @test compare["input_count"]==2
    @test compare["ratios"]["explicit_n3_fixed"]==[1.,Inf]
    @test compare["ratios"]["explicit_n3_spectral"]==[2.,Inf]
    @test !haskey(compare["ratios"],"explicit_n0_fixed")
    @test count(s->startswith(s,"explicit_"),compare["settings"])==2
    @test all(p->all(s->!startswith(s,"objective_") && !startswith(s,"parameter_"),
        p["settings"]),result["comparison_profiles"])
    external=NumericsResults.paper_presentation_profiles(
        [rows;ppd_fixture(setting="lipschitz",cost=2)];inventory)
    with_external=only(filter(p->p["group"]=="P1" && p["metric"]=="g_evals",external["comparison_profiles"]))
    @test with_external["ratios"]["explicit_n3_fixed"]==[2.,Inf]
    @test with_external["ratios"]["explicit_n3_spectral"]==[4.,Inf]
    @test with_external["ratios"]["lipschitz"]==[1.,Inf]
    @test all(p->all(s->!startswith(s,"objective_") && !startswith(s,"parameter_"),
        p["settings"]),external["comparison_profiles"])
    variant=only(filter(p->p["group"]=="P2" && p["metric"]=="primary_seconds",result["variant_profiles"]))
    @test length(variant["settings"])==8
    @test variant["ratios"]["explicit_n3_fixed"]==[2.]
    @test variant["ratios"]["explicit_n0_fixed"]==[1.]
    @test all(s->startswith(s,"explicit_"),variant["settings"])
    @test any(p->p["group"]=="P2-C1",result["variant_profiles"])
    @test !any(p->p["group"]=="Input-weighted pool",result["variant_profiles"])
    @test all(p->p["input_count"]==1,filter(p->p["group"]=="P2",result["variant_profiles"]))
    @test_throws ErrorException NumericsResults.paper_presentation_profiles([rows;rows[1]])
end

@testset "Plane comparison preserves common, ball and finite populations" begin
    rows=[ppd_fixture(problem="P3",block=block,setting=setting) for block in
        ("dc_squared","db_squared","two_minimizer") for setting in
        ("explicit_n3_fixed","explicit_n3_spectral")]
    append!(rows,[ppd_fixture(problem="P3",block="db_squared",setting="cg_armijo"),
        ppd_fixture(problem="P3",block="dc_squared",setting="bento_subgradient")])
    result=NumericsResults.paper_presentation_profiles(rows)
    common=only(filter(p->p["group"]=="P3 common" && p["metric"]=="g_evals",result["comparison_profiles"]))
    ball=only(filter(p->p["group"]=="P3 compact B" && p["metric"]=="g_evals",result["comparison_profiles"]))
    finite=only(filter(p->p["group"]=="P3 finite DC" && p["metric"]=="g_evals",result["comparison_profiles"]))
    @test common["input_count"]==2
    @test ball["input_count"]==finite["input_count"]==1
    @test !("cg_armijo" in common["settings"])
    @test "cg_armijo" in ball["settings"] && !("bento_subgradient" in ball["settings"])
    @test "bento_subgradient" in finite["settings"] && !("cg_armijo" in finite["settings"])
    variant=only(filter(p->p["group"]=="P3" && p["metric"]=="g_evals",result["variant_profiles"]))
    @test variant["input_count"]==2 && length(variant["settings"])==8
    localrow=ppd_fixture(problem="P4",block="local",status="local_threshold_met")
    @test all(p->occursin("local",p["group"]),
        NumericsResults.paper_presentation_profiles([localrow])["comparison_profiles"])
end

@testset "Failure columns retain all outcome denominators and reject unknown causes" begin
    statuses=Dict("success"=>2,"fail_time"=>1,"fail_inner_time"=>2,"fail_maxit"=>3,
        "fail_maxsolves"=>4,"fail_inner_certificate"=>5,"fail_inner_evaluations"=>6)
    source=Dict{String,Any}("group"=>"P1","setting"=>"explicit_n3_fixed","eligible"=>25,
        "observed"=>23,"success"=>2,"missing"=>2,"statuses"=>statuses)
    result=only(NumericsResults.paper_failures([source]))
    @test result["eligible"]==25 && result["missing"]==2 && result["success"]==2
    @test [result[k] for k in ("run_time","inner_time","outer_iterations","model_solves",
        "certificate","inner_evaluations")]==collect(1:6)
    @test result["failed"]==21 && sum(values(result["failures"]))==21
    localrow=merge(source,Dict("group"=>"P4","success"=>1,"eligible"=>2,"observed"=>2,
        "missing"=>0,"statuses"=>Dict("local_threshold_met"=>1,"fail_inner_evaluations"=>1)))
    @test only(NumericsResults.paper_failures([localrow]))["inner_evaluations"]==1
    bad=merge(source,Dict("statuses"=>Dict("fail_new_cause"=>1)))
    @test_throws ArgumentError NumericsResults.paper_failures([bad])
    @test source["statuses"]==statuses
end

@testset "Mechanisms use exactly the paired g-cost cohort and pooled work" begin
    rows=Dict{String,Any}[]
    for (start,it,er,rr,eg,rg) in ((1,2,2,6,5,17),(2,8,0,2,0,7))
        push!(rows,ppd_fixture(start=start,iterations=it,rejected=er,rejected_g=eg))
        push!(rows,ppd_fixture(start=start,setting="objective_n3_fixed",iterations=it,
            rejected=rr,rejected_g=rg,cost=4))
    end
    append!(rows,[ppd_fixture(start=3,status="fail_time"),
        ppd_fixture(start=3,setting="objective_n3_fixed"),ppd_fixture(start=4)])
    for setting in ("explicit_n3_spectral","objective_n3_spectral")
        push!(rows,ppd_fixture(start=1,setting=setting,iterations=5,rejected=10,rejected_g=30))
    end
    inventory=[ppd_fixture(start=i) for i in 1:5]
    result=NumericsResults.paper_mechanisms(rows;inventory)
    e=only(filter(r->r["group"]=="P1" && r["setting"]=="explicit_n3_fixed",result))
    r=only(filter(r->r["group"]=="P1" && r["setting"]=="objective_n3_fixed",result))
    @test e["n_used"]==e["paired_count"]==2
    @test e["eligible"]==5 && e["excluded"]==3 && e["failed"]==1 && e["missing_run"]==2
    @test e["rejected_trials_total"]==2 && e["iterations_total"]==10
    @test e["rejected_trials_per_update"]==.2
    @test r["rejected_trials_per_update"]==.8
    @test e["rejected_g_total"]==5 && r["rejected_g_total"]==24
    savings=only(filter(r->r["group"]=="P1" && r["ours"]=="explicit_n3_fixed" &&
        r["competitor"]=="objective_n3_fixed" && r["metric"]=="g_evals",
        NumericsResults.paper_statistics(rows;inventory)["savings"]))
    @test e["n_used"]==savings["n_used"] && e["excluded"]==savings["excluded"]
    spectral=only(filter(r->r["setting"]=="explicit_n3_spectral",result))
    @test spectral["n_used"]==1 && spectral["rejected_trials_per_update"]==2
    incomplete=deepcopy(rows);delete!(incomplete[1]["counters"],"g_evals_rejected_trials")
    partial=only(filter(r->r["setting"]=="explicit_n3_fixed",NumericsResults.paper_mechanisms(incomplete;inventory)))
    @test partial["n_used"]==2 && partial["rejected_g_total"]===nothing
    @test partial["missing_rejected_g"]==1
    @test partial["rejected_trials_per_update"]==.2
    zero=[ppd_fixture(iterations=0,rejected=0),ppd_fixture(setting="objective_n3_fixed",iterations=0,rejected=0)]
    @test all(r->r["rejected_trials_per_update"]===nothing,NumericsResults.paper_mechanisms(zero))
    zero[1]["counters"]["g_evals"]=0
    zeroresult=NumericsResults.paper_mechanisms(zero)
    @test all(r->r["n_used"]==0 && r["zero_denominator"]==1,
        filter(r->r["beta_rule"]=="fixed",zeroresult))
    @test all(r->r["n_used"]==0 && r["missing_run"]==1,
        filter(r->r["beta_rule"]=="spectral",zeroresult))
end

@testset "Exact two- and three-dimensional dominated union volumes" begin
    hv=NumericsResults.paper_hypervolume
    @test hv([(1.,3.),(2.,2.)],[4.,4.])==5//1
    @test hv([(1.,3.),(2.,2.),(2.,2.),(3.,3.)],[4.,4.])==5//1
    @test hv(reverse([(1.,3.),(2.,2.),(3.,3.)]),[4.,4.])==5//1
    # Individual volumes are 8 and 3, with intersection volume 2.
    @test hv([(1.,1.,1.),(2.,0.,2.)],[3.,3.,3.])==9//1
    p=[(1.,1.,1.),(2.,0.,2.),(2.,2.,2.),(1.,1.,1.)]
    @test hv(p,[3.,3.,3.])==hv(reverse(p),[3.,3.,3.])==9//1
    @test hv([(4.,0.),(0.,4.),(1.,1.)],[3.,3.])==4//1
    @test hv([(3.,0.,0.)],[3.,3.,3.])==0//1
    @test hv(Tuple{Float64,Float64}[],[3.,3.])==0//1
    @test hv([(-1.,-1.)],[0.,0.])==1//1
    q=Rational{BigInt}(.1)
    @test hv([(.1,.1)],[.3,.3])==(Rational{BigInt}(.3)-q)^2
    @test hv([(.1,.1)],[.3,.3])!=1//25
    @test_throws ArgumentError hv([(NaN,1.)],[2.,2.])
    @test_throws ArgumentError hv([(1.,2.,3.)],[4.,4.])
    @test_throws ArgumentError hv([(1.,)],[2.])
end

@testset "Common hypervolume reference uses the pooled unmerged nondominated front" begin
    sets=Dict("a"=>[(1.,4.),(2.,2.)],"b"=>[(4.,1.),(100.,100.)])
    reference=NumericsResults.paper_hypervolume_reference(sets)
    @test reference==[43//10,43//10]
    @test NumericsResults.paper_hypervolume_reference(reverse(collect(values(sets))))==reference
    @test NumericsResults.paper_hypervolume_reference([[(2.,3.),(4.,3.)]])==[3//1,4//1]
    @test isempty(NumericsResults.paper_hypervolume_reference([Tuple{Float64,Float64}[]]))
    fronts=Dict("sd"=>Dict("settings"=>Dict("a"=>Dict("raw_points"=>[[1.,4.],[2.,2.]],
        "points"=>[[0.,0.]]),"b"=>Dict("raw_points"=>[[4.,1.],[100.,100.]],"points"=>[[0.,0.]]))))
    original=deepcopy(fronts)
    result=NumericsResults.paper_front_hypervolumes(fronts)["sd"]
    @test result["reference"]≈[4.3,4.3]
    @test result["reference_exact"]==[Dict("numerator"=>"43","denominator"=>"10") for _ in 1:2]
    @test result["settings"]["a"]["exact"]==Dict("numerator"=>"559","denominator"=>"100")
    @test result["settings"]["a"]["value"]≈5.59
    @test result["settings"]["a"]["outside_reference"]==0
    @test result["settings"]["b"]["outside_reference"]==1
    @test fronts==original
    emptyfront=Dict("fds"=>Dict("settings"=>Dict("a"=>Dict("raw_points"=>[]))))
    emptyresult=NumericsResults.paper_front_hypervolumes(emptyfront)["fds"]
    @test isempty(emptyresult["reference"])
    @test emptyresult["settings"]["a"]["value"]==0.
end
end
