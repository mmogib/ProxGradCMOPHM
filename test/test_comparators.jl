@testset "Comparator public contract" begin
    @test isdefined(ProxGradCMOPHM,:ComparatorConfig)
    @test isdefined(ProxGradCMOPHM,:COMPARATOR_VERSION)
    @test isdefined(ProxGradCMOPHM,:COMPARATOR_DEFAULTS)
    @test isdefined(ProxGradCMOPHM,:solve_comparator)
end

function comparator_fixture(;rho=2.0,lambda=.1,center=0.0)
    P2Problem(:main,2,2,1,[zeros(2,3)],fill(1/3,3,1),[rho],
        reshape([Rational{BigInt}(center),big(0)//big(1)],2,1),reshape([lambda,.1],2,1),
        nothing,0.0,1.0,:squared,1.0,Dict{String,Any}("fixture"=>true))
end

if isdefined(ProxGradCMOPHM,:ComparatorConfig)
@testset "Comparator settings and certified threshold boundaries" begin
    P=ProxGradCMOPHM
    for method in (:R_fixed,:R_spectral,:P_fixed,:P_spectral,:Liu,:TR)
        c=ComparatorConfig(;method,maxiter=2)
        @test c.core isa P2Config
        @test c.values.method==method
        @test c.core.control==(method in (:R_fixed,:R_spectral) ? :N3 : :N0)
        @test c.core.beta_rule==(method in (:R_spectral,:P_spectral) ? :spectral : :fixed)
    end
    @test_throws ArgumentError ComparatorConfig(method=:bad)
    @test_throws ArgumentError ComparatorConfig(method=:R_fixed,control=:N1)
    @test_throws ArgumentError ComparatorConfig(method=:P_fixed,beta_rule=:spectral)
    @test_throws ArgumentError ComparatorConfig(method=:TR,initialization=:G1)
    P.interval_scope(128) do C,T
        @test P._tr_ratio_decision(C(.1))==:accepted
        @test P._tr_ratio_decision(C(.75))==:expanded
        @test P._tr_ratio_decision(C(.09))==:rejected
        @test P._tr_ratio_decision(P.IA.interval(T,.09,.11))==:unresolved
        @test P._tr_ratio_decision(P.IA.interval(T,.74,.76))==:unresolved
        # Candidate value lower endpoint, not a dual lower bound, is the denominator.
        r=P._tr_ratio([C(1)],[C(4//5)],P.IA.interval(T,-3//10,-1//5))
        @test P._lower(r)<=2//3<=P._upper(r)
        @test P._lower(r)<=1<=P._upper(r)
    end
end

@testset "P spectral proposals clip a reduced nonfinite fallback" begin
    P=ProxGradCMOPHM
    @test isdefined(P,:_comparator_initial_beta)
    if isdefined(P,:_comparator_initial_beta)
        cfg=ComparatorConfig(method=:P_spectral).core
        raw,info=P._spectral_choice(cfg,2.0^-20,BigFloat(NaN),BigFloat(NaN))
        @test raw==2.0^-20
        chosen,details=P._comparator_initial_beta(cfg,raw,info)
        @test chosen==cfg.beta_min
        @test details[:beta_clipped] && details[:beta_initial_clipped]
        @test details[:beta_reason]==:nonfinite_curvature
    end
end

@testset "Shared fixed-point gradients retain precision enclosures" begin
    P=ProxGradCMOPHM; prob=comparator_fixture(); x=ProductPoint(zeros(2),[1.0,0.0])
    ledger=P.EvalLedger(); cache=P._comparator_model_cache(prob,x,ledger)
    a=cache(1.0,53); b=cache(.5,53); c=cache(.5,128); d=cache(.25,128)
    @test a.G==b.G && a.h==b.h
    @test c.G==d.G && c.h==d.h
    @test ledger.counts[:grad_evals]==2prob.m
    @test ledger.counts[:smooth_gradient_reuses]==2
end

@testset "Composite acceptance permits negative canonical c" begin
    # A known scalar ablation witness, embedded in the common product model.
    p=comparator_fixture(rho=7.0,lambda=1.0,center=4//7)
    x=ProductPoint(zeros(2),[1.0,0.0])
    r=solve_comparator(p,x;config=ComparatorConfig(method=:R_fixed,sigma=.1,maxiter=1),track=true)
    @test (r.flag,r.metrics[:termination_reason])==(:fail_maxit,"fail_maxit")
    @test r.iterations==1
    row=first(r.history).values
    @test row[:alpha]==.5
    @test first(row[:c])[2]<0
    @test first(row[:a])[1]>0
    @test row[:control_valid]
    @test all(t[:g_evals]>=0 for t in r.metrics[:trial_records])
    @test r.metrics[:g_evals_at_rejected_trials]==sum(t[:g_evals] for t in
        r.metrics[:trial_records] if t[:status]==:rejected)
    costly=solve_comparator(comparator_fixture(rho=100.0),x;
        config=ComparatorConfig(method=:R_fixed,maxiter=1),track=true)
    @test costly.metrics[:r_trial_g_evals]>0
    @test costly.metrics[:r_trial_g_evals]==sum(t[:g_evals] for t in
        costly.metrics[:trial_records] if t[:status]==:rejected)
    @test costly.metrics[:g_evals_accepted_trials]>0
end

@testset "P and TR retain rejected models and shared assessment" begin
    p=comparator_fixture(rho=100.0); x=ProductPoint(zeros(2),[1.0,0.0])
    for method in (:P_fixed,:P_spectral,:TR)
        r=solve_comparator(p,x;config=ComparatorConfig(;method,maxiter=1,max_reductions=0),track=true)
        @test r.flag in (:success,:fail_maxit)
        @test r.iterations==1
        key=method==:TR ? :tr_unsuccessful : :p_rejected_models
        @test r.metrics[key]>0
        @test count(t->get(t,:rejected,false),r.metrics[:model_problems_detail])==r.metrics[key]
        @test r.metrics[:assessment_solves]==0
        @test r.metrics[:assessment_reuses]>0
        @test r.metrics[:smooth_gradient_reuses]>0
        @test r.metrics[:f_evals_rejected]>0
        trial_keys=[(t[:k],t[:trial_id]) for t in r.metrics[:trial_records]]
        @test length(unique(trial_keys))==length(trial_keys)
        mktempdir() do directory
            db=open_db(joinpath(directory,"comparator.db"))
            try
                ih=register_instance!(db,p,[x])
                eh=ensure_environment!(db,(julia="comparator storage test",))
                cfg=ComparatorConfig(;method,maxiter=1)
                ch,identity=make_config_hash("P2Comparator",COMPARATOR_VERSION,cfg.values,1e-6,1)
                ensure_config!(db,ch,"P2Comparator",COMPARATOR_VERSION,cfg.values,1e-6,1,identity)
                insert_run!(db,(instance_hash=ih,start_id=1,config_hash=ch,environment_hash=eh,
                    replicate=1,status=r.flag,elapsed=r.cpu_time,iterations=r.iterations,
                    f_evals=r.f_evals,metrics=r.metrics);
                    iterations=[merge(copy(h.values),Dict{Symbol,Any}(:k=>h.k,:f_evals=>h.f_evals,:elapsed=>h.elapsed,:status=>get(h.values,:status,:recorded))) for h in r.history],
                    model_calls=r.metrics[:model_calls_detail],trial_records=r.metrics[:trial_records])
                stored=only([row.n for row in DBInterface.execute(db,"SELECT COUNT(*) AS n FROM trial_records")])
                @test stored==length(trial_keys)
            finally
                DBInterface.close!(db)
            end
        end
        @test r.metrics[:time_inclusive]>=r.cpu_time
        @test r.metrics[:time_trials_f]≈sum(t[:time_f] for t in r.metrics[:trial_records]) atol=1e-12 rtol=0
        @test r.metrics[:time_trials_g]≈sum(t[:time_g] for t in r.metrics[:trial_records]) atol=1e-12 rtol=0
        if method==:TR
            @test all(t[:lower]>=.1 for t in r.metrics[:tr_ratio_records] if t[:accepted])
        else
            @test first(r.metrics[:p_beta_accepted])<1
        end
    end
    limited=solve_comparator(p,x;config=ComparatorConfig(method=:TR,maxcalls=1))
    @test limited.flag==:fail_maxsolves
    @test limited.metrics[:model_calls]==1
    @test limited.metrics[:certificate_current]
end

@testset "TR refines a straddling ratio without rejecting it" begin
    p=comparator_fixture(rho=1.9,lambda=0.0)
    x=ProductPoint(zeros(2),[1.0,0.0])
    capped=solve_comparator(p,x;config=ComparatorConfig(method=:TR,maxiter=1,max_precision=53),track=true)
    @test capped.flag==:unresolved_decision
    @test capped.iterations==0 && capped.metrics[:tr_unsuccessful]==0
    @test capped.metrics[:model_solves]==1
    r=solve_comparator(p,x;config=ComparatorConfig(method=:TR,maxiter=1),track=true)
    @test r.flag in (:success,:fail_maxit)
    @test r.iterations==1 && r.metrics[:tr_unsuccessful]==0
    @test r.metrics[:certificate_continuations]>0
    @test first(r.metrics[:trial_records])[:precision]>53
    @test first(r.metrics[:tr_ratio_records])[:lower]>=.1
    equal=solve_comparator(comparator_fixture(rho=1.25,lambda=0.0),x;
        config=ComparatorConfig(method=:TR,maxiter=1),track=true)
    @test first(equal.metrics[:tr_ratio_records])[:lower]==.75
    @test first(equal.metrics[:tr_ratio_records])[:sigma_next]==.5
end

@testset "Liu is a full-step parameter prescription" begin
    p=comparator_fixture(rho=2.0); x=ProductPoint(zeros(2),[1.0,0.0])
    r=solve_comparator(p,x;config=ComparatorConfig(method=:Liu,maxiter=1),track=true)
    @test r.flag in (:success,:fail_maxit)
    @test r.metrics[:liu_l]>r.metrics[:liu_L]
    @test all(row.values[:alpha]==1 for row in r.history if get(row.values,:accepted,false))
    @test r.metrics[:liu_objective_increases]>=0
    c1=generate_instance(block=:c1,d=2,q=2,m=2,base_id=0)
    unavailable=solve_comparator(c1,first(generate_starts(c1));config=ComparatorConfig(method=:Liu))
    @test unavailable.flag==:unavailable
    @test unavailable.iterations==0 && unavailable.metrics[:model_calls]==0
end

@testset "Parameter guards retain the last rejected current-point certificate" begin
    p=comparator_fixture(rho=2.0^60,lambda=0.0)
    x=ProductPoint(zeros(2),[1.0,0.0])
    for method in (:P_fixed,:TR)
        r=solve_comparator(p,x;config=ComparatorConfig(;method,maxiter=1,max_reductions=0),track=true)
        @test (r.flag,r.metrics[:termination_reason])==(:numerical_guard,
            method==:TR ? "TR sigma above guard" : "P beta below guard")
        @test r.iterations==0 && r.x.z==x.z
        @test r.metrics[:native_attempts]==41
        @test r.metrics[:model_calls]==41
        @test r.metrics[:assessment_reuses]==40
        @test r.metrics[:certificate_current]
        @test r.metrics[:native_certificate_current]
        @test all(row[:rejected] for row in r.metrics[:model_problems_detail])
    end
end

@testset "Unit-step comparator histories coincide with the core" begin
    p=comparator_fixture(rho=1.0); x=ProductPoint(zeros(2),[1.0,0.0])
    for (method,control) in ((:P_fixed,:N0),(:R_fixed,:N3))
        e=solve_p2(p,x;config=P2Config(;control,maxiter=2),track=true)
        r=solve_comparator(p,x;config=ComparatorConfig(;method,maxiter=2),track=true)
        @test r.x.s==e.x.s && r.x.z==e.x.z && r.flag==e.flag
        for (a,b) in zip(e.history,r.history)
            for key in (:accepted,:status,:beta,:theta_lower,:theta_upper,:F,:nu)
                @test a.values[key]==b.values[key]
            end
            get(a.values,:accepted,false) || continue
            for key in (:alpha,:a,:c,:eta,:nu_next,:Lhat,:g_chord,:admissibility_slack)
                @test a.values[key]==b.values[key]
            end
        end
    end
end

@testset "Deterministic main unit-step histories coincide in every numerical field" begin
    p=generate_instance(;block=:main,d=2,q=2,m=2,base_id=0)
    starts=generate_starts(p);x=first(starts)
    @test p.block==:main && p.metadata["base_id"]==0 && p.metadata["rho0"]==1
    @test (p.d,p.q,p.m)==(2,2,2)
    for (method,control) in ((:P_fixed,:N0),(:R_fixed,:N3))
        e=solve_p2(p,x;config=P2Config(;control,maxiter=50),track=true)
        r=solve_comparator(p,x;config=ComparatorConfig(;method,maxiter=50),track=true)
        @test (r.flag,r.metrics[:termination_reason])==(e.flag,e.metrics[:termination_reason])
        @test e.flag==:success
        @test length(r.history)==length(e.history)
        @test r.x.s==e.x.s && r.x.z==e.x.z
        @test all(t.values[:alpha]==1 for t in e.history if get(t.values,:accepted,false))
        for (a,b) in zip(e.history,r.history)
            @test a.k==b.k
            for key in keys(a.values)
                key==:counters && continue
                @test isequal(a.values[key],b.values[key])
            end
        end
    end
end
end
