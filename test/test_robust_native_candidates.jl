@testset "Robust support candidates use the approved native IPM settings" begin
    P=ProxGradCMOPHM;H=P.HiGHS
    poly=SupportPolytope([1.0 1.0],ones(2),[.5])
    state=P._support_lp_state(poly)
    try
        buffer=zeros(UInt8,1024)
        @test H.Highs_getStringOptionValue(state.pointer,"solver",buffer)==0
        @test unsafe_string(pointer(buffer))=="ipm"
        @test H.Highs_getStringOptionValue(state.pointer,"run_crossover",buffer)==0
        @test unsafe_string(pointer(buffer))=="on"
        tolerance=Ref{Cdouble}(0)
        @test H.Highs_getDoubleOptionValue(state.pointer,"ipm_optimality_tolerance",tolerance)==0
        @test tolerance[]==1e-12
    finally
        P._close_support!(state)
    end
    ledger=P.EvalLedger(oracle_trace=Dict{Symbol,Any}[])
    try
        r=solve_support(poly,[2.,1.];ledger)
        @test r.status==:certified && r.lower<=1.5<=r.upper
        event=only(ledger.support_events)
        @test get(event,:native_lp_solver,nothing)==:ipm
        @test haskey(event,:native_iteration_counts)
        if haskey(event,:native_iteration_counts)
            @test Set(keys(event[:native_iteration_counts]))==Set((:ipm,:simplex,:crossover))
            @test event[:native_iteration_counts][:ipm]!==nothing
        end
    finally
        P._close_support!(ledger)
    end
end

@testset "A native solver status never replaces original-data certification" begin
    P=ProxGradCMOPHM
    poly=SupportPolytope(zeros(0,2),[.1,.2],Float64[])
    data=RobustModel(zeros(1,2),[1.0 1.0;0.0 0.0],[1.,0.],1.,[poly,deepcopy(poly)])
    source=bits->P.interval_scope((C,T)->P._convert_model(data,C),bits)
    function unusual_status(args...;ledger)
        candidate=P._native_compact_candidate(args...;ledger)
        last(ledger.model_events)[:native_status]="MAX_ITERATIONS"
        candidate
    end
    ledger=P.EvalLedger()
    try
        r=P._solve_robust_model(;oracle=source,ledger,time_limit=60.,native_candidate_fn=unusual_status)
        @test r.status==:certified && r.gap<=1e-7
        @test first(ledger.model_events)[:native_status]=="MAX_ITERATIONS"
        @test r.lower<=-P._exact_rational(.1)-1//2<=r.upper
    finally
        P._close_support!(ledger)
    end
end

@testset "Native robust QP is certified against the unchanged model" begin
    P=ProxGradCMOPHM
    poly=SupportPolytope(zeros(0,2),[.1,.2],Float64[])
    data=RobustModel(zeros(1,2),[1.0 1.0;0.0 0.0],[1.,0.],1.,[poly,deepcopy(poly)])
    ledger=P.EvalLedger()
    try
        r=solve_model(data;ledger,gap_abs=1e-7,time_limit=60.)
        exact=-P._exact_rational(.1)-1//2
        @test r.status==:certified
        @test P._exact_rational(r.lower)<=exact<=P._exact_rational(r.upper)
        @test get(first(ledger.model_events),:native_backend,nothing)==:clarabel_compact_float64
        @test get(first(ledger.model_events),:native_solution_finite,false)
        @test all(P.support_feasible(poly,u;bits=r.precision) for u in r.witness)
        @test r.gap<=1e-7
    finally
        P._close_support!(ledger)
    end
end

@testset "A native candidate exception preserves certified fallback and budgets" begin
    P=ProxGradCMOPHM
    @test isdefined(P,:_native_compact_candidate)
    if isdefined(P,:_native_compact_candidate)
        poly=SupportPolytope(zeros(0,2),[.1,.2],Float64[])
        data=RobustModel([1.0 -.4],[.3 -.5;-.2 .6],[.8,-.4],1.,[poly,deepcopy(poly)])
        source=bits->P.interval_scope((C,T)->P._convert_model(data,C),bits)
        failed=(args...;kwargs...)->error("injected native candidate error")
        for limit in (1,100)
            ledger=P.EvalLedger(call_limit=limit)
            try
                r=P._solve_robust_model(;oracle=source,ledger,time_limit=60.,native_candidate_fn=failed)
                @test occursin("injected",first(ledger.model_events)[:native_error])
                @test ledger.counts[:model_calls]<=limit
                if limit==1
                    @test r.status==:fail_maxsolves
                    @test length(ledger.model_events)==1
                else
                    @test r.status==:certified && r.gap<=1e-7
                    @test any(event[:event]==:fallback for event in ledger.model_events)
                end
            finally
                P._close_support!(ledger)
            end
        end
    end
end
