@testset "P2 core controls and geodesic gradients" begin
    for block in (:main,:extension,:c1,:cauchy)
        problem = generate_instance(;block,d=block==:extension ? 5 : 2,q=2,m=2,base_id=0)
        x = first(generate_starts(problem))
        G,h = smooth_gradients(problem,x)
        xi,w = fill(0.03,problem.d),fill(-0.02,problem.q)
        eps = 1e-5
        fd = (smooth_values(problem,product_step(x,xi,w,eps))-
              smooth_values(problem,product_step(x,xi,w,-eps)))/(2eps)
        @test fd ≈ G'*xi+h'*w atol=2e-5 rtol=2e-5
        if block==:c1
            cert = solve_model(problem,x; gap_abs=1e-10)
            @test cert.direction.w[1] ≈ -(problem.linear_s-problem.penalty[1,1]) atol=1e-8
        end
        for control in (:N0,:N1,:N2,:N3)
            seen = Symbol[]
            result = solve_p2(problem,x; config=P2Config(control=control,maxiter=3),
                track=true, penalty_hook=(phase,z)->push!(seen,phase))
            @test result.flag in (:success,:fail_maxit)
            @test result.metrics[:g_evals_at_rejected_trials] == 0
            @test :trial ∉ seen
            @test result.metrics[:model_solves] == result.iterations+1
            @test result.metrics[:time_inclusive] >= result.cpu_time
            @test !isempty(result.history)
            @test all(row.values[:control_valid] for row in result.history if
                      get(row.values,:accepted,false))
        end
    end
    @test initial_alpha(P2Config(initialization=:G0),0.01,1) == 1
    @test initial_alpha(P2Config(initialization=:G1),0.01,1) == .5
    @test initial_alpha(P2Config(initialization=:G2),.1,1) == .2
    @test_throws ArgumentError P2Config(beta=0.0)
end

function scalar_fixture(;rho=2.0,lambda=0.00010000000024999)
    P2Problem(:main,2,2,1,[zeros(2,3)],fill(1/3,3,1),[rho],
        fill(big(0)//big(1),2,1),reshape([lambda,0.1],2,1),
        nothing,0.0,1.0,:squared,1.0,Dict{String,Any}("fixture"=>true))
end
@testset "A control deadline retains work without committing the update" begin
    expired=Ref(false)
    clock=()->(expired[] ? UInt64(1_000_000_000) : UInt64(0))
    x=ProductPoint(zeros(2),[1.0,0.0])
    result=solve_p2(scalar_fixture(rho=100.0,lambda=.1),x;
        config=P2Config(control=:N3,maxiter=1,time_limit=.5),track=true,clock,
        penalty_hook=(phase,z)->(phase==:accepted && (expired[]=true)))
    @test result.flag==:fail_time
    @test result.iterations==0
    @test result.x.z==x.z
    @test isempty(result.history)
    @test result.metrics[:time_controls]>=.5
    @test result.metrics[:budget_checkpoint]==:control_c
    @test result.metrics[:g_evals_at_rejected_trials]==0
end

@testset "History staging cannot commit a step after its deadline" begin
    armed=Ref(false); ticks=Ref(0); at_callback=Ref(0)
    clock=()->(armed[] && (ticks[]+=1); UInt64(0))
    hook=(phase,z)->(phase==:accepted && (armed[]=true))
    x=ProductPoint(zeros(2),[1.0,0.0]); problem=scalar_fixture(rho=100.0,lambda=.1)
    baseline=solve_p2(problem,x;config=P2Config(control=:N3,maxiter=1),track=true,
        clock,penalty_hook=hook,callback=(args...)->(at_callback[]=ticks[]))
    @test baseline.flag==:fail_maxit
    @test at_callback[]>1
    # Expire one clock observation before the post-update budget observation.
    # Before repair this was inside IterRecord construction, after the commit check.
    armed[]=false; ticks[]=0
    cutoff=at_callback[]-1
    deadline_clock=()->begin
        armed[] && (ticks[]+=1)
        ticks[]>=cutoff ? UInt64(1_000_000_000) : UInt64(0)
    end
    result=solve_p2(problem,x;config=P2Config(control=:N3,maxiter=1,time_limit=.5),
        track=true,clock=deadline_clock,penalty_hook=hook)
    @test result.flag==:fail_time
    @test result.iterations==0
    @test isempty(result.history)
    @test result.x.z==x.z
    @test result.metrics[:budget_checkpoint]==:control_commit
end

@testset "Refinement, rejection phases and safety budgets" begin
    x=ProductPoint(zeros(2),[1.0,0.0])
    # Set sigma at the exact full-step margin boundary for the rounded direction.
    R=Rational{BigInt}; lam=R(.1); w=R(Float64(R(-2)+lam))
    delta=lam*(abs(1+w)-1); Q=2w+delta+w^2/2
    sigma=Float64(((1+w)^2-1+delta)/Q)
    near=solve_p2(scalar_fixture(lambda=.1),x;config=P2Config(maxiter=1,sigma=sigma),track=true)
    @test near.flag in (:success,:fail_maxit)
    @test near.metrics[:certificate_continuations]>0
    @test any(r[:precision]>=128 for r in near.metrics[:trial_records])
    @test near.metrics[:model_solves]==near.iterations+1
    armed=Ref(false); after_endpoint=Ref(0)
    capclock=()->(armed[] && (after_endpoint[]+=1)>4 ? UInt64(1_000_000_000) : UInt64(0))
    partial=solve_p2(scalar_fixture(lambda=.1),x;
        config=P2Config(maxiter=1,sigma=sigma,time_limit=.5),track=true,clock=capclock,
        penalty_hook=(phase,z)->(phase==:model_endpoint && (armed[]=true)))
    @test partial.flag==:fail_time
    @test !isempty(partial.metrics[:trial_records])
    @test sum((t[:f_evals] for t in partial.metrics[:trial_records]);init=0)>=1
    @test last(partial.metrics[:trial_records])[:status]==:fail_time
    rejected=solve_p2(scalar_fixture(rho=100.0,lambda=.1),x;
        config=P2Config(maxiter=1,control=:N1),track=true,
        penalty_hook=(phase,z)->(@test phase!=:trial))
    @test rejected.flag in (:success,:fail_maxit)
    @test any(r[:status]==:rejected for r in rejected.metrics[:trial_records])
    @test rejected.metrics[:g_evals_at_rejected_trials]==0
    limited=solve_p2(scalar_fixture(),x;config=P2Config(maxcalls=1),track=true)
    @test limited.flag==:fail_maxsolves
    @test limited.metrics[:model_calls]<=1
    limited_audit=solve_p2(scalar_fixture(),x;config=P2Config(beta=.25,maxcalls=1))
    @test limited_audit.flag==:fail_maxsolves
    @test limited_audit.metrics[:model_solves]==1
    @test limited_audit.metrics[:assessment_solves]==0
    ticks=Ref(UInt64(0))
    fakeclock=()->(ticks[]+=UInt64(1_000_000_000))
    timed=solve_p2(scalar_fixture(),x;config=P2Config(time_limit=.1),clock=fakeclock)
    @test timed.flag==:fail_time
    @test timed.iterations==0
    critical=ProductPoint(zeros(2),zeros(2))
    for beta in (1.0,.25)
        r=solve_p2(scalar_fixture(),critical;config=P2Config(beta=beta),track=true)
        @test r.flag==:success
        @test r.iterations==0
        @test r.metrics[:model_solves]==1
        @test r.metrics[:assessment_solves]==(beta==1 ? 0 : 1)
        @test r.metrics[:crit_upper]<=1e-12
        capcritical=solve_p2(scalar_fixture(),critical;
            config=P2Config(beta=beta,maxcalls=1),track=true)
        @test capcritical.flag==(beta==1 ? :success : :fail_maxsolves)
    end
    rate=solve_p2(scalar_fixture(),critical;config=P2Config(rate_mode=true),track=true)
    @test rate.flag==:success && rate.iterations==0
    @test length(rate.history)==1
end

@testset "Exact nonsmooth reuse and invocation accounting" begin
    P=ProxGradCMOPHM
    prob=scalar_fixture(); x=ProductPoint(zeros(2),[1.0,0.0])
    ledger=P.EvalLedger()
    P.interval_values(prob,x,53;ledger,include_g=true,phase=:accepted)
    first_count=ledger.counts[:g_evals]
    P.interval_values(prob,x,256;ledger,include_g=true,phase=:accepted)
    @test ledger.counts[:g_evals]==first_count
    data=P.interval_model_data(prob,x,1.0,128;ledger)
    v=ProductDirection(zeros(2),zeros(2))
    certify_direction(data,v,[big(1)//big(1)];bits=128,ledger)
    @test ledger.counts[:g_evals]==first_count
    @test ledger.counts[:g_cache_hits]>=2prob.m
    r=solve_p2(prob,x;config=P2Config(maxiter=2),track=true)
    @test r.metrics[:model_calls]==length(r.metrics[:model_calls_detail])
    @test sum(e[:inner_iters] for e in r.metrics[:model_calls_detail])==r.metrics[:model_inner_iters]
    @test all(haskey(e,:problem_id) && haskey(e,:phase) for e in r.metrics[:model_calls_detail])
    @test r.metrics[:model_solves]==count(e->e[:event]==:generator && e[:phase]==:native,
        r.metrics[:model_calls_detail])
    @test r.metrics[:f_evals_rejected]==sum((t[:f_evals] for t in r.metrics[:trial_records]
        if t[:status]==:rejected);init=0)
    critical=ProductPoint(zeros(2),zeros(2))
    sensitivity=solve_p2(prob,critical;config=P2Config(beta=.25),track=true)
    # At exact zero the unchanged native relative test requires a negative
    # upper bound, so reference success rescues this failed native attempt.
    @test sensitivity.flag==:success
    @test sensitivity.metrics[:vnorm_final]===nothing
    @test only(filter(r->r[:phase]==:native,
        sensitivity.metrics[:model_problems_detail]))[:status]==:fail_inner_certificate
    @test sensitivity.metrics[:assessment_vnorm]!==nothing
    cap=solve_p2(prob,x;config=P2Config(max_precision=53,maxiter=1),track=true)
    @test all(t[:precision]<=53 for t in cap.metrics[:trial_records])
    @test all(get(h.values,:control_precision,53)<=53 for h in cap.history)
    @test maximum(e[:precision] for e in cap.metrics[:model_calls_detail])<=53
    diagnostic_problem=generate_instance()
    diagnostic_point=first(generate_starts(diagnostic_problem))
    diagnostic_ledger=P.EvalLedger()
    P.step_diagnostics(diagnostic_problem,diagnostic_point,
        ProductDirection([.03,.02],[.01,-.01]),.5;ledger=diagnostic_ledger)
    @test diagnostic_ledger.counts[:exp_calls]==4
    @test diagnostic_ledger.counts[:log_calls]==3diagnostic_problem.m*(diagnostic_problem.d+1)
    @test diagnostic_ledger.counts[:curvature_evals]==3diagnostic_problem.m
end

@testset "Componentwise controls have independent admissibility witnesses" begin
    P=ProxGradCMOPHM
    for control in (:N0,:N1,:N2,:N3)
        prob=scalar_fixture(rho=100.0,lambda=.1)
        r=solve_p2(prob,ProductPoint(zeros(2),[1.0,0.0]);
            config=P2Config(control=control,maxiter=4),track=true)
        @test r.flag in (:success,:fail_maxit)
        for h in r.history
            get(h.values,:accepted,false) || continue
            row=h.values
            @test 0<=row[:eta][1]<=row[:eta][2]<=1
            @test all(b[1]>=0 for b in row[:nu_next])
            @test all(b[1]>=0 for b in row[:admissibility_slack])
            @test all(>=(0),row[:g_chord])
            # Interval endpoints independently rule out any strict violation.
            @test all(row[:nu_next][i][1] <=
                (1-row[:eta][1])*row[:a][i][2] for i in eachindex(row[:a]))
            control==:N3 && @test all(iszero(b[1]) && iszero(b[2])
                for b in row[:admissibility_slack])
        end
    end
    P.interval_scope(128) do C,T
        @test P._control_certificate(:N0,[C(1)],[C(1)],[C(-1)],C(1),[0//1])[1]==:control_violation
        @test P._control_certificate(:N1,[C(1)],[C(1)],[C(.5)],C(.5),[-1//1])[1]==:control_violation
        # Equal maxima permit eta=0; an expired maximum permits eta=1.
        for ratios in ([C(0),C(.5)],[C(1),C(1)])
            eta=P._interval_min(ratios)
            state,slack=P._control_certificate(:N2,[C(1),C(1)],[C(1),C(1)],
                [C(1)-t for t in ratios],eta,[0//1,0//1];ratios)
            @test state==:valid
            @test all(P._lower(t)>=0 for t in slack)
        end
    end
end
