@testset "Overflowing trial margins escalate precision without a new direction" begin
    P=ProxGradCMOPHM
    problem=P2Problem(:cauchy,2,2,1,[zeros(2,3)],fill(1/3,3,1),[100.0],
        fill(big(0)//big(1),2,1),zeros(2,1),nothing,0.0,1.0,:cauchy,1.0,
        Dict{String,Any}())
    point=ProductPoint([sinh(2.0),0.0],[1.0,0.0])
    result=solve_p2(problem,point;config=P2Config(beta=1000.0,maxiter=1),track=true)
    result.flag in (:success,:fail_maxit) || @info "large trial failure" reason=result.metrics[:termination_reason]
    @test result.flag in (:success,:fail_maxit)
    @test result.iterations==1
    trials=result.metrics[:trial_records]
    @test first(trials)[:status]==:rejected
    @test first(trials)[:precision]>53
    @test all(isfinite(b) for t in trials if t[:margin_bounds]!==nothing
        for pair in t[:margin_bounds] for b in pair)
    @test result.metrics[:g_evals_at_rejected_trials]==0
    native=filter(r->r[:phase]==:native,result.metrics[:model_problems_detail])
    @test length(native)==length(unique(r[:k] for r in native))
    @test all(r->r[:beta]==1000.0,native)
end
