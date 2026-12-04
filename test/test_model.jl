@testset "Certified weighted l1 direction models" begin
    for m in (1,2,3,5), beta in (0.25,1.0,4.0)
        G = repeat([1.0,0.0],1,m)
        data = L1Model(G,zeros(2,m),fill(0.2,2,m),zeros(2),beta)
        result = solve_model(data; gap_abs=1e-10)
        @test result.status == :certified
        @test result.lower <= -BigFloat(beta)/2 <= result.upper
        @test result.upper-result.lower <= 1e-10
        @test result.direction.xi ≈ [-beta,0.0] atol=1e-7
        @test norm(result.direction.w) <= 1e-7
    end
    kink = L1Model(zeros(2,2),zeros(2,2),ones(2,2),[1.0,0.0],1.0)
    r = solve_model(kink; gap_abs=1e-12)
    @test r.lower <= -0.5 <= r.upper
    @test r.direction.w ≈ [-1.0,0.0] atol=1e-8
    @test r.deltas[1][1] <= -1 <= r.deltas[1][2]
    critical = L1Model(zeros(2,1),zeros(2,1),ones(2,1),zeros(2),1.0)
    r0 = solve_model(critical; gap_abs=1e-12)
    @test -r0.lower <= 1e-12
    @test r0.upper == 0
    @test_throws ArgumentError certify_direction(kink,r.direction,[-1//1,2//1])
    for g in ([1.0 -1.0;0.2 0.0],[1.0 1.0;0.0 0.0])
        data = L1Model(g,[0.3 -0.2;0.0 0.1],[0.2 0.5;0.4 0.1],[0.1,-0.2],1.0)
        cert = solve_model(data; gap_abs=1e-10)
        @test cert.status == :certified
        best_grid = minimum(model_value(data,[a,b],[c,d])
            for a in -1.0:0.5:1.0, b in -1.0:0.5:1.0,
                c in -1.0:0.5:1.0, d in -1.0:0.5:1.0)
        @test cert.lower <= best_grid
        @test cert.upper <= best_grid+1e-9
        @test cert.gap <= 1e-10
    end
end

@testset "Interrupted model invocations retain elapsed records" begin
    P=ProxGradCMOPHM; ledger=P.EvalLedger()
    @test_throws ErrorException solve_model(nothing;ledger,oracle=bits->error("injected coefficient failure"))
    @test length(ledger.model_events)==1
    @test haskey(only(ledger.model_events),:elapsed)
    @test only(ledger.model_events)[:status]!=:started
end

@testset "Caps include internal model continuations" begin
    P=ProxGradCMOPHM
    data=L1Model([1e6 0.0 1e6;0.0 2e6 2e6],zeros(2,3),
        fill(.2,2,3),zeros(2),1.0)
    ledger=P.EvalLedger(call_limit=1)
    r=solve_model(data;gap_abs=1e-10,ledger)
    @test r.status==:fail_maxsolves
    @test ledger.counts[:model_calls]==1
    @test length(ledger.model_events)==1
    r=solve_model(data;gap_abs=1e-10,time_limit=1e-12)
    @test r.status==:fail_inner_certificate
end

@testset "Simplex validity uses exact sums" begin
    data=L1Model(ones(2,3),zeros(2,3),ones(2,3),zeros(2),1.0)
    v=ProductDirection(zeros(2),zeros(2))
    @test_throws ArgumentError certify_direction(data,v,fill(1/3,3))
end

@testset "Fixed-endpoint refinement preserves the direction" begin
    data=L1Model([1.0 -0.5;0.2 0.1],zeros(2,2),fill(.1,2,2),[.2,0.0],1.0)
    r=solve_model(data;gap_abs=1e-10)
    xi,w=copy(r.direction.xi),copy(r.direction.w)
    before=r.gap
    refine_certificate!(r,256)
    @test r.direction.xi==xi && r.direction.w==w
    @test r.gap<=before
    @test r.lower<=r.upper
end

@testset "High precision candidate fallback is independently certified" begin
    data=L1Model([1e6 0.0 1e6;0.0 2e6 2e6],zeros(2,3),
                 fill(.2,2,3),zeros(2),1.0)
    r=solve_model(data;gap_abs=1e-10,time_limit=60.0)
    @test r.status==:certified
    @test r.lower<=big"-400000000000"<=r.upper
    @test r.gap<=1e-10
    @test r.backend==:clarabel_bigfloat
end

@testset "Native l1 errors preserve candidates and certification" begin
    P=ProxGradCMOPHM
    data=L1Model(ones(2,3),zeros(2,3),fill(.2,2,3),zeros(2),1.0)
    # Native status is deliberately absent: only independent bounds accept a candidate.
    v,omega,source=P._l1_native_candidate(data,[-1.0,-1.0,0.0,0.0],[-.2,-.3,-.5])
    @test source==:native_primal_dual
    @test sum(omega)==1 && all(>=(0),omega)
    L,_,U,_=certify_direction(data,v,omega;bits=128)
    @test L<=-1<=U && U-L<1e-12
    v,omega,source=P._l1_native_candidate(data,nothing,nothing)
    @test source==:zero_seed
    @test all(iszero,v.xi) && all(iszero,v.w)
    @test omega==fill(big(1)//big(3),3)
    _,_,source=P._l1_native_candidate(data,fill(NaN,4),[-.2,-.3,-.5])
    @test source==:native_dual

    missing_native=(data,seconds;diagnostics)->begin
        merge!(diagnostics,Dict(:native_run_code=>-1,:native_model_status=>4,
            :native_inner_iters_available=>false,:candidate_source=>:zero_seed))
        v,omega,_=P._l1_native_candidate(data,nothing,nothing)
        v,omega,nothing
    end
    ledger=P.EvalLedger()
    r=solve_model(data;ledger,native_candidate_fn=missing_native,time_limit=60.0)
    @test r.status==:certified && r.gap<=1e-7
    @test r.backend==:clarabel_bigfloat
    @test r.inner_iters===nothing
    @test r.trace[1][:native_run_code]==-1
    @test any(e->e[:event]==:fallback && e[:inner_iters]>0,r.trace)
    @test P._model_iteration_total(ledger.model_events)===nothing
    @test ledger.counts[:model_calls]==length(ledger.model_events)
    capped=solve_model(data;ledger=P.EvalLedger(call_limit=1),
        native_candidate_fn=missing_native)
    @test capped.status==:fail_maxsolves
    timed=solve_model(data;native_candidate_fn=missing_native,time_limit=1e-12)
    @test timed.status==:fail_inner_certificate

    diagnostics=Dict{Symbol,Any}()
    _,_,iters=P._highs_candidate(data;diagnostics,
        run_fn=backend->error("injected native solve failure"))
    @test occursin("injected native solve failure",diagnostics[:native_exception])
    @test iters===nothing
    @test_throws InterruptException P._highs_candidate(data;
        run_fn=backend->throw(InterruptException()))
end

@testset "Weighted l1 native diagnostic modes and logs" begin
    P=ProxGradCMOPHM
    data=L1Model(ones(2,3),zeros(2,3),fill(.2,2,3),zeros(2),1.0)
    mktempdir() do dir
        for legacy in (true,false)
            log_path=joinpath(dir,"native_$legacy.log")
            diagnostics=Dict{Symbol,Any}()
            _,_,iters=P._highs_candidate(data;diagnostics,legacy,log_path)
            @test iters!==nothing && iters>=0
            @test diagnostics[:native_finite_primal]
            @test diagnostics[:native_finite_dual]
            @test diagnostics[:native_model_status]==7
            @test isfile(log_path) && occursin("HiGHS",read(log_path,String))
            @test !legacy || diagnostics[:legacy_has_values] && diagnostics[:legacy_has_duals]
        end
    end
    diagnostics=Dict{Symbol,Any}()
    v,om,_=P._highs_candidate(data;diagnostics,run_fn=backend->begin
        P.HiGHS.Highs_run(backend)
        -1 # Deterministic finite-result/native-error regression.
    end)
    @test diagnostics[:native_run_code]==-1
    L,_,U,_=certify_direction(data,v,om;bits=128)
    @test U-L<1e-7
end
@testset "Small-beta native QP scaling certificate fixture" begin
    P=ProxGradCMOPHM
    # An analytic three-objective model with common flat slope. The exact
    # solution has xi=0, w1=-beta*0.01 and theta=-beta*0.01^2/2.
    beta=1e-4
    G=1e-3.*[1.0 0.0 -1.0; 0.0 1.0 -1.0]
    h=[0.02 0.02 0.02; 0.0 0.0 0.0; 0.0 0.0 0.0]
    data=L1Model(G,h,fill(0.01,3,3),zeros(3),beta)
    native_info=Dict{Symbol,Any}()
    v,omega,_=P._highs_candidate(data;diagnostics=native_info)
    lo,_,hi,_=certify_direction(data,v,omega;bits=128)
    native_gap=P._gap(lo,hi)
    # v=beta*u, |z+v|=beta*|z/beta+u| makes the model beta
    # times a unit-beta QP with unchanged gradients, penalties and weights.
    unit=L1Model(G,h,data.penalty,data.z/beta,1.0)
    scaled_info=Dict{Symbol,Any}()
    u,weights,_=P._highs_candidate(unit;diagnostics=scaled_info)
    scaled=ProductDirection(beta.*u.xi,beta.*u.w)
    L,_,U,_=certify_direction(data,scaled,weights;bits=128)
    scaled_gap=P._gap(L,U)
    @test U<0
    @test scaled_gap<=1e-7
    @test P._relative_gap_ok(scaled_gap,U,0.01)
    @test U≈-5e-9 rtol=0.01
    ledger=P.EvalLedger()
    result=solve_model(data;gap_rel=0.01,ledger)
    @test result.status==:certified
    @test result.backend==:highs_rescaled
    @test P._relative_gap_ok(result.gap,result.upper,0.01)
    fallbacks=filter(e->e[:event]==:fallback,ledger.model_events)
    @test length(fallbacks)==1
    @test get(only(fallbacks),:backend,nothing)==:highs_rescaled
    @test get(only(fallbacks),:coordinate_scale,nothing) isa Float64
    @test ledger.counts[:model_calls]==length(ledger.model_events)
    @test all(e->haskey(e,:elapsed),ledger.model_events)
    absolute=P.EvalLedger()
    ordinary=solve_model(data;gap_rel=0.0,ledger=absolute)
    @test ordinary.status==:certified
    @test ordinary.backend==:highs
    @test absolute.counts[:model_calls]==1
    capped=P.EvalLedger(); capped.call_limit=2
    limited=solve_model(data;gap_rel=0.01,ledger=capped)
    @test limited.status==:fail_maxsolves
    @test capped.counts[:model_calls]==2
    exact_budget=P.EvalLedger(); exact_budget.call_limit=3
    recovered=solve_model(data;gap_rel=0.01,ledger=exact_budget)
    @test recovered.status==:certified
    @test exact_budget.counts[:model_calls]==3
    @test P._l1_rescaling(L1Model(G,h,data.penalty,data.z,1.0))===nothing
    oversized=L1Model(G,h,data.penalty,fill(1e308,3),beta)
    @test P._l1_rescaling(oversized)===nothing
    subnormal=L1Model(G,h,data.penalty,[nextfloat(0.0),0.0,0.0],4.0)
    @test P._l1_rescaling(subnormal)===nothing
    interrupted=P.EvalLedger()
    oracle=bits->begin
        if !isempty(interrupted.model_events) &&
                get(last(interrupted.model_events),:backend,nothing)==:highs_rescaled
            throw(P.ModelBudgetError(:fail_time,"rescaled certificate deadline fixture"))
        end
        P.interval_scope((C,T)->P._convert_model(data,C),bits)
    end
    stopped=solve_model(nothing;oracle,gap_rel=0.01,ledger=interrupted)
    @test stopped.status==:fail_time
    rescaled=last(interrupted.model_events)
    @test rescaled[:backend]==:highs_rescaled
    @test rescaled[:inner_iters]==rescaled[:native_qp_iteration_count]
    @test stopped.inner_iters==P._model_iteration_total(interrupted.model_events)
    @test all(e->haskey(e,:elapsed),interrupted.model_events)
    unknown=solve_model(data;gap_rel=0.01,native_candidate_fn=(model,seconds;diagnostics)->begin
        v,om,_=P._highs_candidate(model,seconds;diagnostics)
        (v,om,nothing)
    end)
    @test unknown.status==:certified
    @test unknown.backend==:highs_rescaled
    @test unknown.inner_iters===nothing
    recover_ledger=P.EvalLedger()
    recover_oracle=bits->begin
        if !isempty(recover_ledger.model_events) &&
                get(last(recover_ledger.model_events),:backend,nothing)==:highs_rescaled
            error("rescaled candidate certification fixture")
        end
        P.interval_scope((C,T)->P._convert_model(data,C),bits)
    end
    fallback=solve_model(nothing;oracle=recover_oracle,gap_rel=0.01,ledger=recover_ledger)
    @test fallback.status==:certified
    @test fallback.backend==:clarabel_bigfloat
    failed=only(filter(e->get(e,:backend,nothing)==:highs_rescaled,recover_ledger.model_events))
    @test failed[:status]==:candidate_error
    @test occursin("rescaled candidate certification fixture",failed[:error])
    @test all(e->haskey(e,:elapsed),recover_ledger.model_events)
    invocation=Ref(0)
    pre_return=P.EvalLedger()
    partial_candidate=(model,seconds;diagnostics)->begin
        invocation[]+=1
        invocation[]==2 && error("rescaled native invocation fixture")
        P._highs_candidate(model,seconds;diagnostics)
    end
    partial=solve_model(data;gap_rel=0.01,ledger=pre_return,
        native_candidate_fn=partial_candidate)
    @test invocation[]==2
    @test partial.status==:certified
    @test partial.backend==:clarabel_bigfloat
    @test partial.inner_iters===nothing
    @test P._model_iteration_total(pre_return.model_events)===nothing
    @test any(e->get(e,:status,nothing)==:candidate_error &&
        occursin("rescaled native invocation fixture",get(e,:error,"")),pre_return.model_events)
end
