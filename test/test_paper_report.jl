using Test
using .NumericsResults
import SQLite, JSON, DBInterface

function paper_fixture(; group="P1", block="sd", setting="explicit_n3_fixed",
        start=1, g=1, status="success", f=[0.0, 4.0])
    Dict{String,Any}("problem"=>group, "block"=>block, "instance_key"=>block,
        "start_id"=>start, "setting"=>setting, "method"=>startswith(setting,"scalarization:") ? "scalarization" : "core",
        "initialization"=>"G0", "status"=>status, "final_f"=>f, "iterations"=>2,
        "model_solves"=>1, "primary_seconds"=>Float64(g), "inclusive_seconds"=>Float64(g)+1,
        "counters"=>Dict("g_evals"=>g), "times"=>Dict("time_assess"=>0.1))
end

@testset "Full profile populations fit the page without altering values" begin
    if get(ENV,"PROXGRAD_TEST_REPORT_PLOTS","0")=="1"
        NR=NumericsResults
        cases=[("P1","sd"),("P2","main"),("P2","c1"),("P3","dc_squared"),
            ("P3","db_squared"),("P3","dh_squared"),("P4","likelihood_n3_m2")]
        rows=Dict{String,Any}[]
        for (problem,block) in cases, (i,setting) in enumerate(NR.PAPER_ALL_SETTINGS)
            row=paper_fixture(group=problem,block=block,setting=setting,g=i,
                status=problem=="P4" ? "local_threshold_met" : "success")
            NR._paper_eligible(row,setting) && push!(rows,row)
        end
        profiles=NR.paper_presentation_profiles(rows)
        original=deepcopy(profiles)
        if !isdefined(NR,:_paper_profiles_figure)
            pushfirst!(LOAD_PATH,joinpath(@__DIR__,"..","analysis","report"))
            Base.include(NR,joinpath(@__DIR__,"..","analysis","paper_plots.jl"))
        end
        mktempdir() do dir
            for (key,variants,panels,nrows,maxheight) in (("comparison_profiles",false,14,4,21),
                    ("variant_profiles",true,10,3,15))
                metadata=Base.invokelatest(NR._paper_profiles_figure,joinpath(dir,key*".pdf"),
                    profiles[key],variants ? NR.PAPER_OURS : NR.PAPER_ALL_SETTINGS;variants)
                @test metadata["panels"]==panels && metadata["rows"]==nrows
                @test metadata["width_cm"]==16.4 && metadata["height_cm"]<=maxheight
                @test metadata["minimum_base_font_pt"]>=7
            end
            retained=get(ENV,"PROXGRAD_TEST_PROFILE_LAYOUT_OUTPUT","")
            isempty(retained) || (mkpath(dirname(retained));cp(dir,retained))
        end
        @test profiles==original
    end
end

@testset "Local P4 completions are distinct from certified results" begin
    r=paper_fixture(group="P4",block="likelihood_n3_m2",setting="explicit_n0_fixed",status="local_threshold_met")
    @test NumericsResults._report_success(r)
    @test !NumericsResults._report_success(merge(r,Dict("status"=>"success")))
    @test !NumericsResults._report_success(merge(r,Dict("problem"=>"P3")))
    stats=NumericsResults.paper_statistics([r])
    item=only(filter(x->x["group"]=="P4" && x["setting"]=="explicit_n0_fixed",stats["outcomes"]))
    @test item["success"]==item["eligible"]==1
    @test !any(x->x["group"]=="P4" && x["setting"]=="bento_subgradient",stats["outcomes"])
    @test any(x->occursin("P4",x["group"]) && occursin("local",x["group"]),stats["profiles"])
    @test all(x->x["input_count"]==1,stats["pooled_profiles"])
end

@testset "Two-path witness view checks saved work and geometry" begin
    @test isdefined(NumericsResults,:paper_witness_view)
    if isdefined(NumericsResults,:paper_witness_view)
        paths=[Dict{String,Any}("selection"=>side,"control"=>"N$k","iterations"=>4,
            "rejected_trials"=>1,"raw_path_identity"=>side,"status"=>"success","disk_points"=>[[0.,0.],[.2,s],
                [.47,-s/2],[.465,s/4],[.463,-s/8]]) for (side,s) in (("negative",-.1),("positive",.1)) for k in 0:3]
        view=NumericsResults.paper_witness_view(paths)
        @test length(view.paths)==2
        @test view.evidence["controls_coincide"]
        @test !view.evidence["overshoot_verified"]
        broken=deepcopy(paths);broken[1]["disk_points"][2][1]+=.01
        @test_throws ArgumentError NumericsResults.paper_witness_view(broken)
        zero_paths=deepcopy(paths)
        for p in zero_paths
            p["iterations"]=0;p["rejected_trials"]=0;p["disk_points"]=[[0.,0.]]
        end
        @test !NumericsResults.paper_witness_view(zero_paths).evidence["overshoot_verified"]
        subulp=deepcopy(paths);subulp[1]["raw_path_identity"]="different exact path"
        @test_throws ArgumentError NumericsResults.paper_witness_view(subulp)
        if haskey(ENV,"PROXGRAD_TEST_WITNESS_DB")
            db=NumericsResults.readonly_db(ENV["PROXGRAD_TEST_WITNESS_DB"])
            saved=try NumericsResults.paper_paths(db) finally DBInterface.close!(db) end
            actual=NumericsResults.paper_witness_view(saved)
            @test length(actual.paths)==2
            @test actual.evidence["overshoot_verified"]
            @test actual.evidence["iterations"]==217 && actual.evidence["rejected_trials"]==1
        end
    end
end

@testset "P4 local measures and box activity are reported read only" begin
    mktempdir() do dir
        database=joinpath(dir,"local.sqlite");db=NumericsResults.open_results(database)
        try
            SQLite.execute(db,"INSERT INTO instances VALUES (1,'P4','local','likelihood_n3_m2','{\"n\":3,\"m\":2}',NULL)")
            SQLite.execute(db,"INSERT INTO starts VALUES (1,1,'1',1,NULL)")
            SQLite.execute(db,"INSERT INTO sessions VALUES ('test','spd','{}',NULL,NULL)")
            SQLite.execute(db,"INSERT INTO settings VALUES (1,'explicit_n0_fixed','core','N0','fixed','G0','{}','{}')")
            SQLite.execute(db,"""INSERT INTO runs(run_id,instance_id,start_id,setting_id,session_id,status,
                iterations,primary_seconds,counters_json,times_json,caps_json)
                VALUES (1,1,1,1,'test','local_threshold_met',2,1,'{\"g_evals\":3,\"spd_warm_attempts\":2,\"spd_warm_wins\":1}','{}','{}')""")
            SQLite.execute(db,"CREATE TABLE local_results(run_id INTEGER PRIMARY KEY REFERENCES runs,measure REAL,source TEXT,reason TEXT,beta REAL,value REAL,box_activity_json TEXT)")
            a=JSON.json(Dict("lower_active"=>true,"upper_active"=>false,"eigenvalues"=>[.5,1.,1.5],"max_violation"=>0.))
            SQLite.execute(db,"INSERT INTO local_results VALUES (1,5e-7,'local_beta_one',NULL,1,-5e-7,?)",(a,))
        finally DBInterface.close!(db) end
        original=read(database)
        db=NumericsResults.readonly_db(database)
        data=try NumericsResults.paper_data(db) finally DBInterface.close!(db) end
        @test only(data["runs"])["local_measure"]==5e-7
        a=only(NumericsResults.paper_spd_activity(data["runs"]))
        @test a["lower_active"]==a["either_active"]==1 && a["upper_active"]==0
        stats=only(NumericsResults.paper_spd_solver_statistics(data["runs"]))
        @test stats["counters"]["spd_warm_wins"]==1
        @test read(database)==original
    end
end

@testset "P3 path decoding and read-only disk report" begin
    mktempdir() do dir
        path=joinpath(dir,"plane.sqlite")
        db=NumericsResults.open_results(path)
        try
            SQLite.execute(db,"INSERT INTO instances VALUES (1,'P3','normal','dc_squared','{\"d\":2,\"m\":2}',NULL)")
            SQLite.execute(db,"INSERT INTO instances VALUES (2,'P3','witness','two_minimizer','{\"d\":2,\"m\":2}',NULL)")
            SQLite.execute(db,"INSERT INTO starts VALUES (1,1,'1',1,NULL)")
            SQLite.execute(db,"INSERT INTO starts VALUES (2,2,'1',1,NULL)")
            SQLite.execute(db,"INSERT INTO sessions VALUES ('test','plane','{}',NULL,NULL)")
            SQLite.execute(db,"CREATE TABLE paths(run_id INTEGER REFERENCES runs,k INTEGER,point_json TEXT,PRIMARY KEY(run_id,k))")
            point(x,y)=JSON.json([Dict("numerator"=>string(x),"denominator"=>"1"),
                Dict("numerator"=>string(y),"denominator"=>"1")])
            for id in 1:9
                k=id==1 ? 0 : (id-2)%4
                side=id<=5 ? "negative" : "positive"
                key=id==1 ? "explicit_n0_fixed" : "explicit_n$(k)_fixed_selection_$side"
                selection=JSON.json(Dict("selection"=>side))
                SQLite.execute(db,"INSERT INTO settings VALUES (? ,?,'core',?,'fixed','G0',?,'{}')",(id,key,"N$k",selection))
                iid=id==1 ? 1 : 2
                SQLite.execute(db,"""INSERT INTO runs(run_id,instance_id,start_id,setting_id,session_id,status,
                    iterations,primary_seconds,counters_json,times_json,caps_json)
                    VALUES (?,?,?,?,'test','fail_maxit',1,1,'{\"g_evals\":3}','{}','{}')""",(id,iid,iid,id))
                id==1 && continue
                SQLite.execute(db,"INSERT INTO paths VALUES (?,0,?)",(id,point(0,0)))
                SQLite.execute(db,"INSERT INTO paths VALUES (?,1,?)",(id,point(1,side=="negative" ? -1 : 1)))
            end
        finally
            DBInterface.close!(db)
        end
        original=read(path)
        db=NumericsResults.readonly_db(path)
        data=try NumericsResults.paper_data(db) finally DBInterface.close!(db) end
        @test length(data["paths"])==8
        @test all(p->length(p["disk_points"])==2,data["paths"])
        @test first(data["paths"])["disk_points"][2]≈[1,-1]/(sqrt(3)+1)
        # A sub-ulp difference in stored coordinates must survive the disk
        # projection when deciding whether four original paths coincide.
        altered=joinpath(dir,"subulp.sqlite");cp(path,altered)
        altered_db=SQLite.DB(altered)
        try
            q=big(2)^100
            point=JSON.json([Dict("numerator"=>string(q+1),"denominator"=>string(q)),
                Dict("numerator"=>"-1","denominator"=>"1")])
            SQLite.execute(altered_db,"UPDATE paths SET point_json=? WHERE run_id=2 AND k=1",(point,))
        finally DBInterface.close!(altered_db) end
        altered_db=NumericsResults.readonly_db(altered)
        changed=try NumericsResults.paper_paths(altered_db) finally DBInterface.close!(altered_db) end
        @test changed[1]["disk_points"]==data["paths"][1]["disk_points"]
        @test_throws ArgumentError NumericsResults.paper_witness_view(changed)
        stats=NumericsResults.paper_statistics(data["runs"];inventory=data["inventory"])
        @test all(p->p["input_count"]==1,stats["pooled_profiles"])
        @test read(path)==original
    end
end

@testset "Problem 3 method eligibility excludes the separate two-minimizer paths" begin
    NR=NumericsResults
    own="explicit_n3_fixed"
    normal=[paper_fixture(group="P3",block=b,setting=s) for b in ("dc_squared","hb_cauchy")
        for s in (own,"objective_n3_fixed")]
    append!(normal,[paper_fixture(group="P3",block="dc_squared",setting="bento_subgradient"),
        paper_fixture(group="P3",block="hb_cauchy",setting="cg_armijo")])
    diagnostic=paper_fixture(group="P3",block="two_minimizer",setting="explicit_n0_fixed_selection_positive")
    old=[paper_fixture()]
    before=NR.paper_statistics(old)
    stats=NR.paper_statistics([old;normal;diagnostic])
    outcome(s)=only(filter(r->r["group"]=="P3" && r["setting"]==s,stats["outcomes"]))
    @test outcome(own)["eligible"]==2
    @test outcome("cg_armijo")["eligible"]==1
    @test outcome("bento_subgradient")["eligible"]==1
    @test !any(r->occursin("selection",r["setting"]),stats["outcomes"])
    @test filter(r->r["group"]=="P1",stats["outcomes"])==before["outcomes"]
    @test all(r->r["input_count"]==3,stats["pooled_profiles"])
    profiles=filter(r->startswith(r["group"],"P3"),stats["profiles"])
    @test length(profiles)==6
    @test sort!(unique(r["input_count"] for r in profiles))==[1,2]
    bad=paper_fixture(group="P3",block="dc_squared",setting="cg_armijo")
    @test_throws Exception NR.paper_statistics([normal;bad])
end

@testset "Front view preserves capped outliers without hiding the trade-off" begin
    front=NumericsResults.paper_fronts([
        paper_fixture(f=[0.,4.]),paper_fixture(start=2,f=[2.,1.]),
        paper_fixture(setting="chen_average",f=[2000.,4000.]),
        paper_fixture(start=101,setting="scalarization:sd:1",f=[10.,.8])])["sd"]
    original=deepcopy(front)
    view=NumericsResults.paper_front_view(front,["explicit_n3_fixed","chen_average","scalarization"])
    @test view.limits[1]<0 && 10<view.limits[2]<20
    @test view.limits[3]<.8 && 4<view.limits[4]<5
    @test view.outside["chen_average"]==1
    @test view.outside["explicit_n3_fixed"]==view.outside["scalarization"]==0
    @test front==original
end

@testset "Paper report populations and paired denominators" begin
    a="explicit_n3_fixed"; b="objective_n3_fixed"
    rows=[paper_fixture(start=1,g=1),paper_fixture(start=1,setting=b,g=2),
        paper_fixture(start=2,g=3),paper_fixture(start=2,setting=b,g=24),
        paper_fixture(start=3,g=0),paper_fixture(start=3,setting=b,g=1),
        paper_fixture(start=4,g=12,status="fail_time"),paper_fixture(start=4,setting=b,g=1),
        paper_fixture(start=101,setting="scalarization:sd:1"),
        paper_fixture(group="P2",block="c1",start=1,status="fail_time")]
    report=NumericsResults.paper_statistics(rows)
    outcome=only(filter(r->r["group"]=="P1" && r["setting"]==a,report["outcomes"]))
    @test (outcome["success"],outcome["eligible"])==(3,4)
    @test !any(r->r["setting"]=="lipschitz" && r["group"]=="P2-C1", report["outcomes"])
    work=only(filter(r->r["group"]=="P1" && r["setting"]==a && r["metric"]=="g_evals", report["work"]))
    @test (work["mean"],work["median"],work["n_used"])==(4/3,1,3)
    savings=only(filter(r->r["group"]=="P1" && r["ours"]==a && r["metric"]=="g_evals",report["savings"]))
    @test savings["geomean"]≈4
    @test (savings["median"],savings["n_used"],savings["excluded"],savings["zero_denominator"])==(5,2,2,1)
    p=only(filter(r->r["group"]=="P1" && r["metric"]=="g_evals",report["profiles"]))
    @test length(p["settings"])==22
    @test p["ratios"][a]==[1,1,1,Inf]
    @test p["input_count"]==4
    pooled=only(filter(r->r["metric"]=="g_evals",report["pooled_profiles"]))
    @test pooled["input_count"]==5
    @test length(pooled["settings"])==8
    @test count(isinf,pooled["ratios"][a])==2
    # An interrupted database can have stored inputs without any run for that input.
    inventory=[rows;paper_fixture(start=5)]
    unfinished=NumericsResults.paper_statistics(rows;inventory)
    outcome=only(filter(r->r["group"]=="P1" && r["setting"]==a,unfinished["outcomes"]))
    @test (outcome["eligible"],outcome["missing"])==(5,1)
    p=only(filter(r->r["group"]=="P1" && r["metric"]=="g_evals",unfinished["profiles"]))
    @test last(p["ratios"][a])==Inf && p["input_count"]==5
end

@testset "Published componentwise front metrics, endpoint budgets and empirical extrema" begin
    a="explicit_n3_fixed"
    rows=[paper_fixture(start=1,f=[0.,40.]),paper_fixture(start=2,f=[1.,30.]),
        paper_fixture(start=3,f=[3.,10.],status="fail_time"),paper_fixture(start=4,f=[1.,30.]),
        paper_fixture(start=101,setting="scalarization:sd:1",f=[4.,0.]),
        paper_fixture(start=102,setting="scalarization:sd:2",f=[1.,29.]),
        paper_fixture(start=1,setting="explicit_n0_fixed",f=nothing)]
    data=NumericsResults.paper_fronts(rows)["sd"]
    @test length(data["reference"])==3
    front=data["settings"][a]
    @test (front["runs"],front["available"],front["unique"])==(4,3,2)
    @test front["purity"]≈0.5
    @test front["gamma"]==30
    @test front["delta"]≈0.75
    @test data["settings"]["scalarization"]["runs"]==2
    @test data["settings"]["explicit_n0_fixed"]["purity"]===nothing
    @test length(data["settings"])==23
    fds=[paper_fixture(block="fds",start=1,f=[0.,2.,5.]),paper_fixture(block="fds",start=2,f=[2.,0.,5.])]
    f=NumericsResults.paper_fronts(fds)["fds"]["settings"][a]
    @test f["gamma"]==2
    @test f["delta"]===nothing
    # The prescribed local set contains distinct returned endpoints even when one
    # of those endpoints is dominated within the same setting.
    localset=[paper_fixture(f=[0.,4.]),paper_fixture(start=2,f=[1.,5.])]
    f=NumericsResults.paper_fronts(localset)["sd"]["settings"][a]
    @test f["unique"]==2 && f["purity"]==0.5
    # Failed endpoints do not enter either local gaps or empirical extrema.
    beyond=[paper_fixture(start=1,f=[1.,3.]),paper_fixture(start=2,f=[4.,2.]),
        paper_fixture(start=3,f=[10.,1.],status="fail_time"),
        paper_fixture(start=101,setting="scalarization:sd:1",f=[0.,4.]),
        paper_fixture(start=102,setting="scalarization:sd:2",f=[5.,0.])]
    f=NumericsResults.paper_fronts(beyond)["sd"]["settings"][a]
    @test f["gamma"]==3
    @test f["delta"]≈0.75
end

@testset "Only successful endpoints determine merged fronts and hypervolume" begin
    NR=NumericsResults; a="explicit_n3_fixed"
    for (block,points) in (("sd",[[1.,4.],[4.,1.],[2.,2.],[0.,0.]]),
            ("fds",[[1.,4.,3.],[4.,1.,3.],[2.,2.,2.],[0.,0.,0.]]))
        good=[paper_fixture(block=block,f=points[1]),paper_fixture(block=block,start=2,f=points[2]),
            paper_fixture(block=block,start=101,setting="scalarization:$block:1",f=points[3])]
        bad=[paper_fixture(block=block,start=3,status="fail_time",f=points[4]),
            paper_fixture(block=block,start=4,status="fail_maxit",f=points[1]),
            paper_fixture(block=block,start=5,status="fail_time",f=[NaN]),
            paper_fixture(block=block,start=102,setting="scalarization:$block:2",status="fail_time",f=points[4])]
        rows=[good;bad]; original=deepcopy(rows)
        before=NR.paper_fronts(good); after=NR.paper_fronts(rows)
        @test after[block]["reference"]==before[block]["reference"]
        @test after[block]["raw_reference"]==before[block]["raw_reference"]
        @test NR.paper_front_hypervolumes(after)==NR.paper_front_hypervolumes(before)
        localset=after[block]["settings"][a]
        for key in ("points","raw_points","purity","gamma","delta","raw_purity","raw_gamma","raw_delta")
            @test localset[key]==before[block]["settings"][a][key]
        end
        @test (localset["runs"],localset["success"],localset["available"],localset["missing"])==(5,2,2,0)
        @test localset["excluded_failed_endpoints"]==2
        @test localset["removed_raw_unique"]==1
        @test after[block]["settings"]["scalarization"]["excluded_failed_endpoints"]==1
        @test after[block]["settings"]["scalarization"]["raw_points"]==[points[3]]
        @test isequal(rows,original)
        empty=NR.paper_fronts(bad)[block]
        @test isempty(empty["reference"]) && isempty(empty["settings"][a]["raw_points"])
    end
end

@testset "Relative front groups are global, deterministic, and do not chain" begin
    NR=NumericsResults
    a=(1.,2.); b=(1.0 + .8e-6,2.); c=(1.0 + 1.6e-6,2.)
    sets=Dict("a"=>[c,a],"b"=>[b])
    merged=NR.paper_merge_points(sets)
    @test length(merged.groups)==2
    @test merged.mapping[a]==merged.mapping[b]==a
    @test merged.mapping[c]==c
    @test merged==NR.paper_merge_points(Dict("renamed_b"=>[b],"renamed_a"=>[a,c]))
    @test all(group->all(p->all(q->NR.paper_front_close(p,q),group),group),merged.groups)
    scaled=NR.paper_merge_points(Dict(k=>[Tuple(1000 .* collect(p)) for p in v] for (k,v) in sets))
    @test length(scaled.groups)==length(merged.groups)
    @test NR.paper_front_close((0.,1.),(0.,1.))
    @test !NR.paper_front_close((0.,1.),(1e-30,1.))
    rows=[paper_fixture(setting="explicit_n0_fixed",start=1,f=[1.,2.]),
        paper_fixture(setting="explicit_n0_fixed",start=2,f=[2.,1.]),
        paper_fixture(setting="tanabe_armijo",start=1,f=[1.0 + .1e-6,2.]),
        paper_fixture(setting="tanabe_armijo",start=2,f=[2.,1.0 + .1e-6])]
    front=NR.paper_fronts(rows)["sd"]
    @test front["settings"]["tanabe_armijo"]["raw_purity"]==0
    @test front["settings"]["tanabe_armijo"]["purity"]==1
    @test front["settings"]["tanabe_armijo"]["points"]==front["settings"]["explicit_n0_fixed"]["points"]
    @test all(p->Tuple(p) in Set(Tuple(r["final_f"]) for r in rows),front["reference"])
    withjos=[rows;paper_fixture(block="jos1")]
    @test !haskey(NR.paper_fronts(withjos),"jos1")
    @test only(filter(r->r["group"]=="P1" && r["setting"]=="explicit_n3_fixed",NR.paper_statistics(withjos)["outcomes"]))["observed"]==1
end

@testset "Rate illustration selects a complete recorded path in each stratum" begin
    function history(id,block,k;common=2.,norm=3.,status="accepted")
        Dict("run_id"=>id,"block"=>block,"instance_key"=>"case$id","start_id"=>1,
            "setting"=>"explicit_n0_fixed","parameters"=>Dict(),"k"=>k,"sequence"=>k,
            "reference_upper"=>common,"native_upper"=>99.0,"vnorm_upper"=>norm,"status"=>status)
    end
    traces=[history(1,"main",0;common=nothing),history(2,"main",0),history(2,"main",1;common=1.),
        history(2,"main",2;common=0.1,norm=nothing,status="terminal"),history(3,"c1",0)]
    rates=NumericsResults.paper_rates(traces)
    @test getindex.(rates,"run_id")==[2,3]
    @test rates[1]["common_upper"]==[2.,1.,0.1]
    @test rates[1]["direction_norm_upper"]==[3.,3.,nothing]
end

@testset "Read-only publication data extraction" begin
    mktempdir() do dir
        database=joinpath(dir,"fixture.sqlite")
        db=NumericsResults.open_results(database)
        try
            for (j, (problem,block)) in enumerate([("P1","jos1"),("P1","sd"),("P2","main"),("P2","c1")])
                SQLite.execute(db,"INSERT INTO instances VALUES (?,?,?,?,?,NULL)",
                    (j,problem,block,block,JSON.json(Dict("d"=>2,"q"=>20,"n"=>4,"m"=>2))))
                SQLite.execute(db,"INSERT INTO starts VALUES (?,?,?,1,NULL)",(j,j,"1"))
            end
            SQLite.execute(db,"INSERT INTO sessions VALUES ('fixture','test','{}',NULL,NULL)")
            SQLite.execute(db,"INSERT INTO settings VALUES (1,'explicit_n3_fixed','core','N3','fixed','G0','{}','{}')")
            for id in 1:4
                SQLite.execute(db,"""INSERT INTO runs(run_id,instance_id,start_id,setting_id,session_id,status,
                    iterations,model_solves,primary_seconds,counters_json,times_json,caps_json,final_f_json)
                    VALUES (?,?,?,1,'fixture','success',1,2,1,'{"g_evals":3,"g_evals_rejected_trials":0}','{}','{}','[2,3]')""",(id,id,id))
                id<3 && continue
                for k in 0:1
                    SQLite.execute(db,"INSERT INTO traces VALUES (?,?,?,1,0,1,0,1,'native_conversion',0,1,NULL,'accepted')",(id,k,k))
                end
            end
            SQLite.execute(db,"INSERT INTO settings VALUES (2,'chen_average','chen_average','average','fixed','G0','{}','{}')")
            SQLite.execute(db,"""INSERT INTO runs(run_id,instance_id,start_id,setting_id,session_id,status,
                iterations,model_solves,primary_seconds,counters_json,times_json,caps_json,final_f_json)
                VALUES (5,2,2,2,'fixture','fail_time',2,3,120,'{"g_evals":5}','{}','{}','[2000,4000]')""")
            SQLite.execute(db,"INSERT INTO settings VALUES (3,'objective_n3_fixed','full_objective','N3','fixed','G0','{}','{}')")
            SQLite.execute(db,"""INSERT INTO runs(run_id,instance_id,start_id,setting_id,session_id,status,
                iterations,model_solves,primary_seconds,counters_json,times_json,caps_json,final_f_json)
                VALUES (6,3,3,3,'fixture','success',1,2,1,'{"g_evals":6,"g_evals_rejected_trials":3}','{}','{}','[2,3]')""")
        finally
            DBInterface.close!(db)
        end
        original=read(database)
        db=NumericsResults.readonly_db(database)
        try
            data=NumericsResults.paper_data(db)
            @test length(data["inventory"])==4
            @test length(data["runs"])==6
            @test first(filter(r->r["setting"]=="explicit_n3_fixed",data["runs"]))["counters"]["g_evals"]==3
        finally
            DBInterface.close!(db)
        end
        @test read(database)==original
    end
end
