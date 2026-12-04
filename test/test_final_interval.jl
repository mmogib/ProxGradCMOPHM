function final_interval_fixture()
    P2Problem(:main,2,2,1,[zeros(2,3)],fill(1/3,3,1),[2.0],
        fill(big(0)//big(1),2,1),zeros(2,1),nothing,0.0,1.0,:squared,1.0,
        Dict{String,Any}(),nothing)
end

@testset "Native certificate survives a failed final assessment" begin
    P=ProxGradCMOPHM;p=final_interval_fixture();x=ProductPoint(zeros(2),[1.0,0.0])
    function fail_assessment(prob,point;ledger,kwargs...)
        if ledger.model_context[:phase]==:assessment
            P._begin_model_call!(ledger)
            throw(P.ModelBudgetError(:fail_time,"injected assessment deadline"))
        end
        solve_model(prob,point;ledger,kwargs...)
    end
    r=P._solve_p2(p,x;config=P2Config(beta=.25,tolerance=1.0),model_solve_fn=fail_assessment)
    @test (r.flag,r.metrics[:model_calls],r.metrics[:termination_reason])==
        (:fail_time,2,"injected assessment deadline")
    @test r.metrics[:assessment_solves]==1
    @test r.metrics[:final_current_interval_available]
    @test r.metrics[:final_criticality_source]==:native_converted
    @test r.metrics[:final_crit_lower]<=2<=r.metrics[:final_crit_upper]
end

@testset "A certified earlier point stays unavailable after an update" begin
    P=ProxGradCMOPHM;p=final_interval_fixture();x=ProductPoint(zeros(2),[1.0,0.0])
    function fail_later(prob,point;ledger,kwargs...)
        if ledger.model_context[:k]>0
            P._begin_model_call!(ledger)
            throw(P.ModelBudgetError(:fail_time,"injected next-point deadline"))
        end
        solve_model(prob,point;ledger,kwargs...)
    end
    r=P._solve_p2(p,x;model_solve_fn=fail_later)
    @test r.flag==:fail_time && r.iterations==1
    @test r.metrics[:model_calls]==2
    @test !r.metrics[:final_current_interval_available]
    @test r.metrics[:final_criticality_source]==:unavailable
    @test r.metrics[:final_crit_lower]===nothing && r.metrics[:final_crit_upper]===nothing
end

@testset "Every shared method records its actual native quadratic coefficient" begin
    P=ProxGradCMOPHM;p=final_interval_fixture();x=ProductPoint(zeros(2),[1.0,0.0])
    for method in (:R_fixed,:R_spectral,:P_fixed,:P_spectral,:Liu,:TR)
        r=solve_comparator(p,x;config=ComparatorConfig(;method,maxiter=1),track=true)
        @test r.metrics[:final_current_interval_available]
        @test r.metrics[:final_criticality_point_matches]
        beta=r.metrics[:final_criticality_beta]
        @test beta>0
        if r.metrics[:final_criticality_source]==:native_converted
            models=filter(row->row[:phase]==:native && row[:k]==r.iterations &&
                row[:status]==:certified,r.metrics[:model_problems_detail])
            @test any(row[:beta]==beta for row in models)
            name=r.metrics[:final_criticality_parameter_name]
            value=r.metrics[:final_criticality_parameter]
            @test name==(method==:TR ? :sigma : method==:Liu ? :l : :beta)
            @test beta==(name==:beta ? value : inv(value))
        else
            @test beta==1
            @test r.metrics[:final_criticality_source]==:reference_beta_one
        end
    end
end

@testset "Final interval readers independently check point and conversion" begin
    P=ProxGradCMOPHM;p=final_interval_fixture();x=ProductPoint(zeros(2),[1.0,0.0])
    r=solve_p2(p,x;config=P2Config(beta=.25,maxiter=0))
    row=P._experiment_json(r.metrics)
    merge!(row,Dict("iterations"=>r.iterations,"status"=>string(r.flag),
        "x_final"=>Dict("s"=>r.x.s,"z"=>r.x.z)))
    @test P._experiment_current_interval(row)!==nothing
    bad=deepcopy(row);bad["final_criticality_point"]["z"][1]+=eps(1.)
    @test P._experiment_current_interval(bad)===nothing
    bad=deepcopy(row);bad["final_criticality_iterate"]=1
    @test P._experiment_current_interval(bad)===nothing
    bad=deepcopy(row);delete!(bad,"final_criticality_iterate");delete!(bad,"iterations")
    @test P._experiment_current_interval(bad)===nothing
    bad=deepcopy(row);delete!(bad,"final_current_interval_available")
    @test P._experiment_current_interval(bad)===nothing
    bad=deepcopy(row);bad["final_crit_upper"]=0
    @test P._experiment_current_interval(bad)===nothing
    failed=deepcopy(row)
    merge!(failed,Dict("task_key"=>"f","instance_key"=>"i","start_id"=>1,"setting"=>"b",
        "block"=>"main","status"=>"fail_time","tolerance"=>1e-6,
        "final_crit_lower"=>0,"final_crit_upper"=>4,
        "final_criticality_theta_lower"=>-1,"final_criticality_theta_upper"=>0))
    success=Dict("task_key"=>"s","instance_key"=>"i","start_id"=>1,"setting"=>"a",
        "block"=>"main","status"=>"success")
    pairs=[(id="pair",left="a",right="b")]
    close=P.experiment_close_calls([success,failed],[];pairs,fixed=[])
    @test length(close.tasks)==2 && isempty(close.unclassified)
    failed["final_current_interval_available"]=false
    close=P.experiment_close_calls([success,failed],[];pairs,fixed=[])
    @test isempty(close.tasks) && length(close.unclassified)==1
end

@testset "Certified final criticality is available after a skipped assessment" begin
    p=final_interval_fixture();x=ProductPoint(zeros(2),[1.0,0.0])
    for beta in (.25,2.0)
        r=solve_p2(p,x;config=P2Config(beta=beta,maxiter=0),track=true)
        @test r.flag==:fail_maxit && r.iterations==0
        @test r.metrics[:model_calls]==1 && r.metrics[:assessment_solves]==0
        @test !r.metrics[:certificate_current]
        @test get(r.metrics,:final_current_interval_available,false)
        if get(r.metrics,:final_current_interval_available,false)
            @test r.metrics[:final_criticality_source]==:native_converted
            @test r.metrics[:final_criticality_beta]==beta
            @test r.metrics[:final_criticality_point_matches]
            @test r.metrics[:final_crit_lower]<=2<=r.metrics[:final_crit_upper]
        end
    end
end

@testset "Final criticality conversion rounds both endpoints outward" begin
    P=ProxGradCMOPHM
    @test isdefined(P,:_reference_criticality_interval)
    if isdefined(P,:_reference_criticality_interval)
        for beta in (.125,3.0,1.0)
            lower=-(big(2)^300+3)//big(2)^301
            upper=-(big(2)^300+1)//big(2)^301
            lo,hi=P._reference_criticality_interval(lower,upper,beta)
            scale=inv(P._exact_rational(beta))
            @test P._exact_rational(lo)<=min(1,scale)*(-upper)
            @test P._exact_rational(hi)>=max(1,scale)*(-lower)
            @test lo<=hi
        end
    end
end

@testset "Interrupted final solve cannot borrow a stale interval" begin
    P=ProxGradCMOPHM;p=final_interval_fixture();x=ProductPoint(zeros(2),[1.0,0.0])
    function interrupted(prob,point;ledger,kwargs...)
        P._begin_model_call!(ledger)
        throw(P.ModelBudgetError(:fail_time,"injected inside final solve"))
    end
    r=P._solve_p2(p,x;model_solve_fn=interrupted)
    @test r.flag==:fail_time && r.metrics[:model_calls]==1
    @test !get(r.metrics,:final_current_interval_available,true)
    @test get(r.metrics,:current_interval_reason,nothing)!==nothing
end
