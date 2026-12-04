# This coordinate is exact for certification, but rejects Float64 native setup.
# It exercises standalone recovery without changing a global native-run method.
struct _SupportRecoveryCoordinate <: Real
    value::Float64
end
Base.isfinite(x::_SupportRecoveryCoordinate)=isfinite(x.value)
Base.Float64(::_SupportRecoveryCoordinate)=error("injected native coordinate conversion failure")
ProxGradCMOPHM._exact_rational(x::_SupportRecoveryCoordinate)=ProxGradCMOPHM._exact_rational(x.value)

@testset "Failed native support candidates recover through certification" begin
    P=ProxGradCMOPHM
    poly=SupportPolytope([1.0 1.0],ones(2),[.5])
    ledger=P.EvalLedger()
    @test hasproperty(ledger,:support_highs_run_fn)
    if hasproperty(ledger,:support_highs_run_fn)
        failed=Ref{Any}(nothing)
        ledger.support_highs_run_fn=(ptr,book,kind)->begin
            failed[]=book.support_states[poly.H]
            -1
        end
        try
            result=try
                solve_support(poly,[2.0,1.0];ledger,gap_abs=1e-10)
            catch err
                err
            end
            @test result isa P.SupportCertificate
            if result isa P.SupportCertificate
                @test result.status==:certified
                @test result.backend==:clarabel_bigfloat
                @test result.lower<=3//2<=result.upper
                @test P._gap(result.lower,result.upper)<=1e-10
                @test P.support_feasible(poly,result.primal;bits=result.precision)
            end
            @test failed[]!==nothing && failed[].pointer==C_NULL
            @test !haskey(ledger.support_states,poly.H)
            event=only(ledger.support_events)
            @test get(event,:native_error_code,nothing)==-1
            @test get(event,:native_error_stage,nothing)==:highs_run
            @test get(event,:native_model_status,nothing) isa Int
            @test get(event,:native_state_discarded,false)
            @test get(event,:fallback_taken,false)
            @test get(event,:fallback_backend,nothing)==:clarabel_bigfloat
            @test get(ledger.counts,:support_native_errors,0)==1
            @test get(ledger.counts,:support_candidate_fallbacks,0)==1
            attempts=get(event,:support_fallback_attempts,Any[])
            @test length(attempts)==1
            if length(attempts)==1
                attempt=only(attempts)
                @test attempt[:precision]==128
                @test attempt[:backend]==:clarabel_bigfloat
                @test attempt[:status]==:certified
                @test attempt[:elapsed_seconds]>=attempt[:candidate_seconds]>=0
            end
        finally
            P._close_support!(ledger)
        end
    end
end

@testset "Standalone support error collectors restore their scoped sink" begin
    P=ProxGradCMOPHM
    poly=SupportPolytope([1.0 1.0],ones(2),[.5])
    z=_SupportRecoveryCoordinate.([2.,1.])
    outer=Dict{Symbol,Any}[]; inner=Dict{Symbol,Any}[]
    failure=ErrorException("injected collector scope failure")
    value=P._with_support_error_events(outer) do
        result=solve_support(poly,z)
        @test result.status==:certified && result.backend==:clarabel_bigfloat
        @test result.lower<=3//2<=result.upper
        @test length(outer)==1
        solve_support(poly,[2.,1.])
        @test length(outer)==1
        caught=try
            P._with_support_error_events(inner) do
                solve_support(poly,z)
                throw(failure)
            end
        catch err
            err
        end
        @test caught===failure
        @test length(inner)==1
        @test length(outer)==1
        # The production recorder now sees the restored outer scope.
        P._record_support_error_event!(only(inner))
        @test length(outer)==2
        :scope_return_value
    end
    @test value==:scope_return_value
    @test all(e[:status]==:certified && e[:elapsed]>=0 for e in outer)
    @test all(e[:native_state_discarded] && e[:fallback_taken] for e in outer)
    @test all(!isempty(e[:support_fallback_attempts]) for e in outer)
    P._record_support_error_event!(first(outer))
    @test length(outer)==2 && length(inner)==1
end

@testset "Native support log setup preserves known error operations" begin
    P=ProxGradCMOPHM
    poly=SupportPolytope([1.0 1.0],ones(2),[.5])
    state=P._support_lp_state(poly)
    try
        for stage in (:highs_log_file,:highs_log_to_console,:highs_log_output_flag)
            caught=try P._oracle_highs_log_check(-1,state.pointer,:support,stage) catch err; err end
            @test caught isa P._SupportNativeError
            if caught isa P._SupportNativeError
                @test caught.code==-1 && caught.stage==stage
                @test caught.model_status isa Int
                @test caught.diagnostic_reason===nothing
            end
        end
        for kind in (:l1,:support_probe)
            caught=try P._oracle_highs_log_check(-1,state.pointer,kind,:highs_log_file) catch err; err end
            @test caught isa ErrorException
            @test !(caught isa P._SupportNativeError)
        end
    finally
        P._close_support!(state)
    end
end

if hasproperty(ProxGradCMOPHM.EvalLedger(),:support_highs_run_fn)
@testset "Support error disposal and the next native state" begin
    P=ProxGradCMOPHM
    poly=SupportPolytope([1.0 1.0],ones(2),[.5])
    old=Ref{Any}(nothing); new=Ref{Any}(nothing); calls=Ref(0)
    runner=(ptr,book,kind)->begin
        calls[]+=1
        if calls[]==1
            old[]=book.support_states[poly.H]
            return -1
        end
        new[]=book.support_states[poly.H]
        P._oracle_highs_run(ptr,book,kind)
    end
    ledger=P.EvalLedger(support_highs_run_fn=runner)
    try
        recovered=solve_support(poly,[2.,1.];ledger)
        rebuilt=solve_support(poly,[1.,-1.];ledger)
        @test recovered.backend==:clarabel_bigfloat
        @test rebuilt.backend==:highs && rebuilt.status==:certified
        @test rebuilt.lower<=2<=rebuilt.upper
        @test old[]!==new[]
        @test old[].pointer==C_NULL && new[].pointer!=C_NULL
        @test ledger.counts[:support_native_errors]==1
        @test ledger.counts[:support_candidate_fallbacks]==1
        @test ledger.counts[:g_lp_solves]==3
    finally
        P._close_support!(ledger)
    end
end

@testset "Support recovery retains failure and cumulative budget outcomes" begin
    P=ProxGradCMOPHM
    poly=SupportPolytope([1.0 1.0],ones(2),[.5])
    for failure in (P.ModelBudgetError(:fail_time,"injected run cap"),InterruptException())
        ledger=P.EvalLedger(support_highs_run_fn=(args...)->throw(failure))
        try
            caught=try solve_support(poly,[2.,1.];ledger) catch err; err end
            @test caught===failure
            @test ledger.counts[:support_native_errors]==0
            @test ledger.counts[:support_candidate_fallbacks]==0
        finally
            P._close_support!(ledger)
        end
    end
    # The native error is recorded before checking the unchanged cumulative cap.
    ledger=P.EvalLedger(support_highs_run_fn=(ptr,book,kind)->begin
        book.inner_deadline_ns=time_ns()-UInt64(1)
        -1
    end)
    try
        @test_throws P.ModelBudgetError solve_support(poly,[2.,1.];ledger)
        event=only(ledger.support_events)
        @test event[:native_error_code]==-1
        @test event[:native_state_discarded]
        @test !event[:fallback_taken]
        @test isempty(event[:support_fallback_attempts])
        @test ledger.counts[:support_native_errors]==1
        @test ledger.counts[:support_candidate_fallbacks]==0
        @test ledger.counts[:g_lp_solves]==1
    finally
        P._close_support!(ledger)
    end
    for cap in (53,100)
        ledger=P.EvalLedger(support_highs_run_fn=(args...)->-1)
        try
            @test_throws P.ModelBudgetError solve_support(poly,[2.,1.];ledger,max_precision=cap)
            @test ledger.counts[:support_candidate_fallbacks]==0
            @test !only(ledger.support_events)[:fallback_taken]
            @test isempty(ledger.support_cache)
        finally
            P._close_support!(ledger)
        end
    end
    # A candidate which cannot meet the requested gap must never enter the cache.
    ledger=P.EvalLedger(support_highs_run_fn=(args...)->-1)
    try
        @test_throws P.ModelBudgetError solve_support(poly,[2.,1.];ledger,
            max_precision=128,gap_abs=1e-100)
        event=only(ledger.support_events)
        @test event[:status]==:failed
        @test only(event[:support_fallback_attempts])[:status]==:uncertified
        @test isempty(ledger.support_cache)
    finally
        P._close_support!(ledger)
    end
    # Trigger a failure inside the real BigFloat candidate, after it is invoked.
    for failure in (ErrorException("injected fallback candidate failure"),
            P.ModelBudgetError(:fail_inner_certificate,"injected fallback cap"),InterruptException())
        ledger=P.EvalLedger(support_highs_run_fn=(args...)->-1)
        ledger.budget_check=()->(ledger.counts[:support_candidate_fallbacks]>0 && throw(failure))
        try
            caught=try solve_support(poly,[2.,1.];ledger) catch err; err end
            @test caught===failure
            event=only(ledger.support_events); attempt=only(event[:support_fallback_attempts])
            @test attempt[:status]==:failed
            @test occursin(sprint(showerror,failure),attempt[:error])
            @test attempt[:elapsed_seconds]>=attempt[:candidate_seconds]>=0
            @test ledger.counts[:support_candidate_fallbacks]==1
            @test isempty(ledger.support_cache)
        finally
            P._close_support!(ledger)
        end
    end
end

@testset "Unavailable native support diagnostics remain explicit" begin
    P=ProxGradCMOPHM
    poly=SupportPolytope([1.0 1.0],ones(2),[.5])
    ledger=P.EvalLedger(support_highs_run_fn=(args...)->error("injected native bridge error"))
    try
        result=solve_support(poly,[2.,1.];ledger)
        @test result.status==:certified && result.lower<=3//2<=result.upper
        event=only(ledger.support_events)
        @test event[:native_error_code]===nothing
        @test event[:native_model_status] isa Int
        @test !isempty(event[:native_diagnostic_reason])
        @test occursin("injected native bridge",event[:native_error])
        @test event[:native_state_discarded]
    finally
        P._close_support!(ledger)
    end
end

@testset "Support recovery intersects an existing certified scalar bound" begin
    P=ProxGradCMOPHM
    poly=SupportPolytope([1.0 1.0],ones(2),[.5]); ledger=P.EvalLedger()
    try
        z=[.3,.7]; exact=P._exact_rational(.7)-P._exact_rational(.3)/2
        prior=solve_support(poly,z;ledger)
        @test P._gap(prior.lower,prior.upper)>0
        ledger.support_highs_run_fn=(args...)->-1
        recovered=solve_support(poly,z;ledger,gap_abs=1e-20)
        @test recovered.status==:certified && recovered.backend==:clarabel_bigfloat
        @test recovered.lower<=exact<=recovered.upper
        @test recovered.lower>=prior.lower && recovered.upper<=prior.upper
        @test P._gap(recovered.lower,recovered.upper)<=1e-20
        @test ledger.counts[:g_cache_hits]==1
        @test ledger.counts[:support_candidate_fallbacks]==1
    finally
        P._close_support!(ledger)
    end
end

@testset "A core run continues after a failed native support candidate" begin
    P=ProxGradCMOPHM
    poly=SupportPolytope([1.0 1.0],fill(.1,2),[.05])
    problem=P2Problem(:robust,2,2,2,[zeros(2,3),zeros(2,3)],fill(1/3,3,2),[2.,3.],
        fill(big(0)//big(1),2,2),zeros(2,2),nothing,0.,1.,:squared,1.,
        Dict{String,Any}("fixture"=>true),[poly,deepcopy(poly)])
    x=ProductPoint(zeros(2),[1.,-.5]); injected=Ref(false)
    function model_with_support_error(prob,point;ledger,kwargs...)
        if !injected[]
            ledger.support_highs_run_fn=(ptr,book,kind)->begin
                injected[]=true
                book.support_highs_run_fn=nothing
                -1
            end
        end
        solve_model(prob,point;ledger,kwargs...)
    end
    r=P._solve_p2(problem,x;config=P2Config(control=:N2,maxiter=2,time_limit=120.,
        inner_time_limit=60.),track=true,model_solve_fn=model_with_support_error)
    @test injected[]
    @test r.flag in (:success,:fail_maxit)
    @test r.iterations>0
    @test r.metrics[:support_native_errors]==1
    @test r.metrics[:support_candidate_fallbacks]>=1
    recovered=filter(e->haskey(e,:native_error),r.metrics[:support_calls_detail])
    @test length(recovered)==1
    @test only(recovered)[:status]==:certified
    @test only(recovered)[:backend]==:clarabel_bigfloat
    @test all(row[:status]==:certified for row in r.metrics[:model_problems_detail])
end

@testset "Error-free support call order and counters are unchanged" begin
    P=ProxGradCMOPHM
    poly=SupportPolytope([1.0 1.0],ones(2),[.5])
    ledgers=[P.EvalLedger(oracle_trace=Dict{Symbol,Any}[]),
        P.EvalLedger(oracle_trace=Dict{Symbol,Any}[],support_highs_run_fn=P._oracle_highs_run)]
    outputs=Any[]
    try
        for ledger in ledgers
            push!(outputs,[solve_support(poly,z;ledger) for z in ([2.,1.],[1.,-1.])])
            @test ledger.counts[:support_native_errors]==0
            @test ledger.counts[:support_candidate_fallbacks]==0
            @test all(!haskey(e,:native_error) for e in ledger.support_events)
        end
        stages(ledger)=[(e[:kind],e[:step],e[:precision]) for e in ledger.oracle_trace]
        @test stages(first(ledgers))==stages(last(ledgers))
        @test [e[:step] for e in first(ledgers).oracle_trace]==
            [:highs_assembly,:highs_setup,:highs_run,:certify,:highs_setup,:highs_run,:certify]
        for (a,b) in zip(outputs...)
            @test (a.lower,a.upper,a.backend,a.precision,a.iterations)==
                (b.lower,b.upper,b.backend,b.precision,b.iterations)
        end
    finally
        foreach(P._close_support!,ledgers)
    end
    problem=generate_instance(block=:main,d=2,q=2,m=2,base_id=0)
    x=first(generate_starts(problem;count=5))
    r=solve_p2(problem,x;config=P2Config(maxiter=1))
    @test r.metrics[:support_native_errors]==0
    @test r.metrics[:support_candidate_fallbacks]==0
end
end
