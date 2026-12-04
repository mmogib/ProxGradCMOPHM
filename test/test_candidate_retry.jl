@testset "Frozen l1 candidates receive one certified coordinate retry" begin
    P=ProxGradCMOPHM
    rescued=Set(["case1_model2","case2_model3","case3_model2"])
    for filename in sort(readdir(joinpath(@__DIR__,"fixtures","native_candidates")))
        saved=P.JSON.parsefile(joinpath(@__DIR__,"fixtures","native_candidates",filename))
        a=saved["coefficients"]
        matrix(k)=reshape(Float64.(a[k]["values"]),Tuple(Int.(a[k]["shape"])))
        data=L1Model(matrix("G"),matrix("h"),matrix("penalty"),
            Float64.(a["z"]),Float64(a["beta"]))
        original=deepcopy(data)
        ledger=P.EvalLedger()
        result=solve_model(data;gap_abs=1e-7,gap_rel=.01,max_precision=128,
            time_limit=30.0,ledger)
        retries=filter(e->get(e,:backend,nothing)==:highs_rescaled,ledger.model_events)
        applicable=P._l1_rescaling(data)!==nothing
        @test length(retries)==Int(applicable)
        @test all(e->e[:candidate_reason]==:absolute_gap,retries)
        @test result.status==:certified
        @test result.gap<=1e-7
        @test P._relative_gap_ok(result.gap,result.upper,.01)
        if saved["label"] in rescued
            @test result.backend==:highs_rescaled
            @test get(ledger.counts,:coordinate_retry_accepts,0)==1
        elseif applicable
            @test result.backend==:clarabel_bigfloat
        end
        @test get(ledger.counts,:coordinate_retries,0)==length(retries)
        @test data.G==original.G && data.z==original.z && data.beta==original.beta
        if saved["label"]=="case1_model2"
            capped=P.EvalLedger(call_limit=2)
            limited=solve_model(data;ledger=capped,gap_rel=.01)
            @test limited.status==:fail_maxsolves
            @test capped.counts[:model_calls]==2
            @test get(capped.counts,:coordinate_retries,0)==0
        end
    end
end
