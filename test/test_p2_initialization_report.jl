using .NumericsResults

function initialization_report_fixture()
    inventory=[Dict{String,Any}("problem"=>"P2","block"=>b,"instance_key"=>key,
        "start_id"=>j,"parameters"=>Dict("d"=>2,"q"=>20,"m"=>2))
        for (b,key,j) in (("main","a",1),("main","a",2),("cauchy","b",1))]
    rows=Dict{String,Any}[]
    function row(block,key,start,init,status,k,g,t)
        base="explicit_n0_fixed"
        push!(rows,Dict{String,Any}("problem"=>"P2","block"=>block,"instance_key"=>key,
            "start_id"=>start,"setting"=>init=="G0" ? base : base*"__"*init,
            "base_setting"=>base,"method"=>"core","initialization"=>init,"status"=>status,
            "iterations"=>k,"primary_seconds"=>t,"counters"=>Dict("g_evals"=>g),
            "times"=>Dict(),"final_f"=>nothing))
    end
    row("main","a",1,"G0","success",2,10,2.)
    row("main","a",2,"G0","fail_time",7,50,120.)
    row("cauchy","b",1,"G0","success",0,0,1.)
    row("main","a",1,"G1","success",4,5,4.)
    row("main","a",2,"G1","success",2,10,1.)
    row("cauchy","b",1,"G1","success",0,0,2.)
    row("main","a",1,"G2","fail_inner_certificate",5,20,3.)
    row("cauchy","b",1,"G2","success",3,3,.5)
    inventory,rows
end

@testset "P2 initialization ratios use matched successful pairs" begin
    N=NumericsResults
    inventory,rows=initialization_report_fixture()
    stats=N.paper_initializations(inventory,rows)
    selected(block,init)=only(filter(r->r["block"]==block && r["setting"]=="explicit_n0_fixed" &&
        r["initialization"]==init,stats))
    base=selected("all","G0");g1=selected("all","G1");g2=selected("all","G2")
    @test (base["eligible"],base["success"])==(3,2)
    @test (g1["eligible"],g1["observed"],g1["success"])==(3,3,3)
    @test (g2["observed"],g2["success"])==(2,1)
    @test g1["ratios"]["primary_seconds"]["geomean"]==2.
    @test g1["ratios"]["g_evals"]["median"]==.5
    @test g1["ratios"]["iterations"]["excluded"]==2
    @test g1["ratios"]["iterations"]["failed"]==1
    @test g1["ratios"]["iterations"]["zero_denominator"]==1
    @test g2["ratios"]["primary_seconds"]["missing_run"]==1
    @test g2["ratios"]["primary_seconds"]["geomean"]==.5
    @test selected("main","G1")["ratios"]["iterations"]["geomean"]==2.
    @test selected("cauchy","G1")["ratios"]["g_evals"]["n_used"]==0
    @test !N.paper_initialization_complete(stats,"G1")
    complete=deepcopy(stats)
    foreach(r->r["observed"]=r["eligible"],complete)
    @test N.paper_initialization_complete(complete,"G1")
    # These extra observations belong to T4, not to the original panel inventory.
    inv=N.paper_inventory(inventory,rows)
    @test sum(r["multiobjective_runs"] for r in inv)==3
    @test_throws Exception N.paper_initializations(inventory,[rows;rows[4]])
    if isdefined(N,:_paper_initial_detail_table)
        io=IOBuffer()
        Base.invokelatest(N._paper_initial_detail_table,io,stats)
        table=String(take!(io))
        @test occursin("G1/G0",table) && occursin("G2/G0",table)
        @test occursin("Geo. mean",table) && occursin("Excluded",table)
    end
end
