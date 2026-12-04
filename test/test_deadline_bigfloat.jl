@testset "Analytic BigFloat fallback has data assembly and solve attribution" begin
    P=ProxGradCMOPHM
    ledger=P.EvalLedger()
    P._begin_deadline_run!(ledger,120.0;model_cap_seconds=30.0)
    data=L1Model(reshape([1.1,2.0],1,2),zeros(1,2),zeros(1,2),[0.0],1.7)
    result=solve_model(data;ledger,gap_abs=1e-50,max_precision=256)
    @test result.status==:certified
    @test result.backend==:breakpoint_bigfloat
    detail=P._deadline_metrics(ledger)[:deadline_overruns]
    @test any(r->r[:step]==:breakpoint_solve && r[:precision]>=128,detail)
    @test any(r->r[:step]==:model_data && r[:precision]>=128,detail)
    @test any(r->r[:step]==:model_assembly && r[:precision]>=128,detail)
end
