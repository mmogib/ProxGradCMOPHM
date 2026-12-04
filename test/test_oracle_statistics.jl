@testset "Opt-in robust oracle stages preserve work and exceptions" begin
    P=ProxGradCMOPHM
    @test isdefined(P,:_oracle_stage)
    if isdefined(P,:_oracle_stage)
        rows=Dict{Symbol,Any}[]; ledger=P.EvalLedger(oracle_trace=rows)
        @test P._oracle_stage(()->7,ledger,:support,:assembly)==7
        @test_throws ErrorException P._oracle_stage(()->error("stage failure"),ledger,:support,:certify;precision=128)
        @test length(rows)==2
        @test rows[1][:status]==:complete && rows[2][:status]==:failed
        @test rows[2][:precision]==128
        @test all(row[:elapsed]>=0 for row in rows)
        poly=SupportPolytope([1.0 1.0],ones(2),[.5]); z=[2.0,1.0]
        plain=P.EvalLedger(); traced=P.EvalLedger(oracle_trace=Dict{Symbol,Any}[])
        a=solve_support(poly,z;ledger=plain); b=solve_support(poly,z;ledger=traced)
        @test (a.lower,a.upper,a.status)==(b.lower,b.upper,b.status)
        @test plain.counts==traced.counts
        @test Set(row[:step] for row in traced.oracle_trace) ⊇ Set((:highs_assembly,:highs_run,:certify))
        P._close_support!(plain);P._close_support!(traced)
    end
end

@testset "Clarabel diagnostics expose backend stage timers" begin
    P=ProxGradCMOPHM
    ledger=P.EvalLedger(oracle_trace=Dict{Symbol,Any}[])
    poly=SupportPolytope([1.0 1.0],ones(2),[.5])
    setprecision(BigFloat,128) do
        P._clarabel_support_candidate(poly,BigFloat[2,1],1e-10,10.;ledger)
    end
    rows=filter(row->row[:step] in (:clarabel_setup,:clarabel_solve),ledger.oracle_trace)
    @test length(rows)==2
    @test all(haskey(row,:clarabel_timers) for row in rows)
    if all(haskey(row,:clarabel_timers) for row in rows)
        @test haskey(rows[1][:clarabel_timers]["inner_timers"],"setup!")
        @test haskey(rows[2][:clarabel_timers]["inner_timers"],"solve!")
        @test rows[2][:native_iterations]>0
    end
end
