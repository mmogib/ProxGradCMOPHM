@testset "Real robust backend warm-up covers native and BigFloat candidates" begin
    report=try
        ProxGradCMOPHM._robust_backend_warmup()
    catch error
        (status=:failed,error=sprint(showerror,error))
    end
    @test (report.status,get(report,:error,nothing))==(:warmed,nothing)
    if report.status==:warmed
        @test report.support==:highs_ipm_and_bigfloat
        @test report.compact==:clarabel_float64_and_bigfloat
        @test length(report.native_inner_iters)==2
        @test length(report.bigfloat_inner_iters)==2
        @test length(report.native_diagnostics)==2
        @test all(d[:certificate_gap]<=1e-7 for d in report.native_diagnostics)
        @test all(d[:native_solution_finite] for d in report.native_diagnostics)
        @test all(d[:native_backend]==:clarabel_compact_float64 for d in report.native_diagnostics)
        @test all((n!==nothing)==d[:native_inner_iters_available] for
            (n,d) in zip(report.native_inner_iters,report.native_diagnostics))
        @test all(n===nothing || n>0 for n in report.native_inner_iters)
    end
end

@testset "Robust production uses a finite independently certified native candidate" begin
    P=ProxGradCMOPHM
    poly=SupportPolytope(Matrix{Float64}(I,2,2),ones(2),fill(.5,2))
    data=RobustModel([1.0 -1.0 0.0; .5 -.25 1.0],fill(.125,2,3),[.125,-.25],1.0,fill(poly,3))
    ledger=P.EvalLedger()
    try
        result=try
            solve_model(data;ledger,gap_abs=1e-7,time_limit=60.0)
        catch error
            (status=:failed,error=sprint(showerror,error))
        end
        @test result.status==:certified
        if result isa ModelCertificate
            @test result.gap<=1e-7
            @test result.lower<=result.upper<=0
            @test all(P.support_feasible(poly,u;bits=result.precision) for u in result.witness)
            @test first(ledger.model_events)[:native_backend]==:clarabel_compact_float64
            @test haskey(first(ledger.model_events),:native_status)
            available=first(ledger.model_events)[:native_inner_iters_available]
            @test (first(ledger.model_events)[:inner_iters]!==nothing)==available
            @test (P._model_iteration_total(ledger.model_events)!==nothing)==available
        end
    finally
        P._close_support!(ledger)
    end
end

@testset "Missing native iteration counts remain explicit" begin
    total=ProxGradCMOPHM._model_iteration_total
    @test total([Dict(:inner_iters=>2),Dict(:inner_iters=>3)])==5
    @test total([Dict(:inner_iters=>nothing),Dict(:inner_iters=>3)])===nothing
    @test total(Dict{Symbol,Any}[])==0
end
