@testset "SQP-GS SPD adapter is available" begin
    @test isdefined(ProxGradCMOPHM,:spd_sqpgs_model)
end

if isdefined(ProxGradCMOPHM,:spd_sqpgs_model)
@testset "Scaled epigraph and logarithmic box preserve feasible model values" begin
    P=ProxGradCMOPHM
    @test isdefined(P,:_spd_sqpgs_scale)
    if isdefined(P,:_spd_sqpgs_scale)
        X=Matrix{Float64}(I,2,2)
        p=P.SPDProblem(;Si=[.1X,.1X],lambda=zeros(2))
        for quadratic in (true,false)
            req=P._spd_sqpgs_request(p,P.spd_pack(X),1.;quadratic)
            scale=P._spd_sqpgs_scale(req)
            @test scale>=maximum(norm(g) for g in eachcol(req.gradients))
            d=.1 .* P.spd_pack(X);physical_t=maximum(req.gradients'*d)
            a=P._spd_sqpgs_terms(req,[d;physical_t/scale])
            @test maximum(a.c)<=1e-14
            @test a.f*scale≈physical_t+(quadratic ? dot(d,d)/2 : 0.) atol=1e-14
        end
        req=P._spd_sqpgs_request(p,P.spd_pack(X),1.;quadratic=false)
        d=-10 .* P.spd_pack(X);scale=P._spd_sqpgs_scale(req)
        a=P._spd_sqpgs_values(req,[d;maximum(req.gradients'*d)/scale])
        @test .1a.f+sum(max.(a.c,0.))>0
    end
end
@testset "Factored SPD spectra retain small positive eigenvalues" begin
    P=ProxGradCMOPHM
    @test isdefined(P,:_spd_sqpgs_spectrum)
    if isdefined(P,:_spd_sqpgs_spectrum)
        X=[1.3 .2;.2 .9]
        p=P.SPDProblem(;Si=[X,X])
        req=P._spd_sqpgs_request(p,P.spd_pack(X),1.)
        for theta in (.17,.37,.72)
            Q=[cos(theta) -sin(theta);sin(theta) cos(theta)]
            D=Q*Diagonal([-43.,.1])*Q';d=P.spd_pack(D)
            s=P._spd_sqpgs_spectrum(req,d)
            @test all(>(0),s.values)
            @test sum(s.logs)≈logdet(Symmetric(X))+tr(D) atol=2e-6
            a=P._spd_sqpgs_terms(req,[d;0.])
            @test isfinite(a.f) && all(isfinite,a.g) && all(isfinite,a.c) && all(isfinite,a.J)
        end
    end
end
@testset "Nonfinite SQP-GS SPD trials remain explicit failures" begin
    P=ProxGradCMOPHM
    X=Matrix{Float64}(I,2,2)
    p=P.SPDProblem(;Si=[1.2X,1.2X],lambda=zeros(2))
    req=P._spd_sqpgs_request(p,P.spd_pack(X),1.)
    @test_throws DomainError P._spd_sqpgs_terms(req,[1000.,0.,0.,0.])
    observer=e->e.event==:qp ? throw(DomainError(Inf,"nonfinite fixture trial")) : nothing
    failed=P._spd_sqpgs_native_solve(req,zeros(3),30.;observer)
    @test failed.code==:QP_ERROR
    @test failed.direction===nothing && failed.epigraph===nothing
    @test occursin("nonfinite fixture trial",failed.exception)
    @test P._spd_sqpgs_evidence(req,nothing)===nothing
    @test req.ledger.counts[:spd_qp_solves]>0
end
@testset "SPD trial values permit original Armijo rejection of extreme steps" begin
    P=ProxGradCMOPHM
    X=Matrix{Float64}(I,2,2)
    p=P.SPDProblem(;Si=[1e5X,1e5X],lambda=zeros(2))
    l=P.EuclideanLedger(;time_limit=120.,inner_time_limit=120.)
    req=P._spd_sqpgs_request(p,P.spd_pack(X),1.;ledger=l,quadratic=false,
        settings=merge(P.SPD_SQPGS_DEFAULTS,(;iter_max=1)))
    z=[.01,.02,.003,.04]
    a=P._spd_sqpgs_terms(req,z);v=P._spd_sqpgs_values(req,z)
    @test a.f==v.f && a.c≈v.c
    outside=P._spd_sqpgs_values(req,[1000.,0.,0.,0.])
    @test outside.f==0. && all(==(Inf),outside.c)
    normal=P.SPDProblem(;Si=[1.2X,1.2X],lambda=zeros(2))
    native_req=P._spd_sqpgs_request(normal,P.spd_pack(X),1.;
        ledger=P.EuclideanLedger(;time_limit=120.,inner_time_limit=120.))
    trace=Any[]
    result=P._spd_sqpgs_native_solve(native_req,zeros(3),120.;observer=e->push!(trace,e))
    @test result.code==:SUCCESS
    @test all(isfinite,result.direction)
    @test any(e->e.event==:trial,trace)
    @test result.solver_result.g_evals<result.solver_result.f_evals
end
@testset "SQP-GS SPD derivatives match independent differences" begin
    P=ProxGradCMOPHM
    for n in (2,3), quadratic in (true,false)
        X=Matrix(Diagonal(collect(range(.8,1.2;length=n))))
        p=P.SPDProblem(;Si=[1.2X,.9X])
        req=P._spd_sqpgs_request(p,P.spd_pack(X),.7;quadratic)
        z=[fill(.03,length(req.x));.04]
        a=P._spd_sqpgs_terms(req,z)
        h=1e-6
        for k in eachindex(z)
            d=zeros(length(z));d[k]=h
            plus=P._spd_sqpgs_terms(req,z+d)
            minus=P._spd_sqpgs_terms(req,z-d)
            @test a.g[k] ≈ (plus.f-minus.f)/(2h) atol=2e-7
            @test a.J[:,k] ≈ (plus.c-minus.c)/(2h) atol=2e-7
        end
    end
end
@testset "Returned endpoints use bounded spectral correction" begin
    P=ProxGradCMOPHM
    X=Matrix{Float64}(I,2,2)
    p=P.SPDProblem(;Si=[1.4X,1.4X],lambda=zeros(2))
    req=P._spd_sqpgs_request(p,P.spd_pack(X),1.)
    for (upper,amount) in ((true,5e-9),(false,5e-9))
        endpoint=Matrix(Diagonal([upper ? 2+amount : .5-amount,1.]))
        raw=P.spd_log(req.x,P.spd_pack(endpoint))
        e=P._spd_sqpgs_evidence(req,raw)
        @test e!==nothing
        if e!==nothing
            ev=eigvals(Symmetric(P.spd_unpack(e.endpoint)))
            @test minimum(ev)>=.5-2e-15 && maximum(ev)<=2+2e-15
            @test Float64.(P.spd_log(req.x,e.endpoint)) ≈ Float64.(e.direction) atol=2e-14
            actual=maximum(req.gradients'*Float64.(e.direction))+sum(abs2,e.direction)/2
            @test e.value ≈ actual atol=1e-14
        end
    end
    @test req.ledger.counts[:spd_rounding_moves]==2
    @test req.ledger.times[:spd_largest_rounding_move] ≈ 5e-9 atol=5e-15
    @test P._spd_sqpgs_evidence(req,[log(2+2e-8),0.,0.])===nothing
    @test req.ledger.times[:spd_largest_box_violation]>=2e-8-2e-15
end
@testset "SQP-GS warm selection and cutoff protection" begin
    P=ProxGradCMOPHM
    X=Matrix{Float64}(I,2,2)
    p=P.SPDProblem(;Si=[1.2X,1.2X],lambda=zeros(2))
    x=P.spd_pack(X)
    native=(req,seed,seconds)->(;direction=(all(iszero,seed) ? .05 : .2).*x,code=:SUCCESS)
    l=P.EuclideanLedger()
    c=P.spd_sqpgs_model(p,x,1.;ledger=l,warm_start=.1x,native_solver=native)
    @test c.seed==:warm && l.counts[:spd_warm_wins]==1
    @test l.counts[:model_calls]==2
    @test c.value<0 && c.threshold_eligible
    bad=(req,seed,seconds)->(;direction=zeros(length(seed)),code=:MAXITER_REACHED)
    err=try P.spd_sqpgs_model(p,x,1.;native_solver=bad);nothing catch e;e end
    @test err isa P.ModelBudgetError && err.status==:fail_inner_evaluations
end
@testset "SQP-GS native SPD epigraph on an analytic commuting model" begin
    P=ProxGradCMOPHM
    X=Matrix{Float64}(I,2,2)
    p=P.SPDProblem(;Si=[1.2X,1.2X],lambda=zeros(2))
    x=P.spd_pack(X)
    l=P.EuclideanLedger(;inner_time_limit=30.)
    c=P.spd_sqpgs_model(p,x,1.;ledger=l)
    @test c.native_code==:SUCCESS && c.threshold_eligible
    @test Float64.(c.direction) ≈ .2x atol=2e-3
    @test c.value ≈ -.04 atol=2e-6
    @test l.counts[:spd_qp_solves]>0 && l.counts[:spd_sampled_points]>0
    @test P.spd_feasible(p,c.endpoint)
end
end
