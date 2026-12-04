function spectral_repair_fixture(;rho=2.0,polytopes=nothing)
    P2Problem(:main,2,2,1,[zeros(2,3)],fill(1/3,3,1),[rho],
        fill(big(0)//big(1),2,1),zeros(2,1),nothing,0.0,1.0,:squared,1.0,
        Dict{String,Any}(),polytopes)
end

@testset "Spectral safeguards and native-first reference assessment" begin
    P=ProxGradCMOPHM
    prob=spectral_repair_fixture()
    x=ProductPoint(zeros(2),[1.0,0.0])
    @testset "Nonpositive and nonfinite curvature retain the current scale" begin
        config=P2Config(beta_rule=:spectral)
        G,h=smooth_gradients(prob,x)
        data=L1Model(G,h,prob.penalty,x.z,1.0)
        chosen,info=P._spectral_beta(config,config.beta,prob,x,x,[big(1)//big(1)],data,P.EvalLedger())
        @test chosen==2.0
        @test info[:beta_reason]==:nonpositive_curvature
        @test get(info,:beta_clipped,nothing)===false
        broken=L1Model(G,fill(NaN,2,1),prob.penalty,x.z,1.0)
        chosen,info=P._spectral_beta(config,config.beta,prob,x,
            ProductPoint(zeros(2),[0.5,0.0]),[big(1)//big(1)],broken,P.EvalLedger())
        @test chosen==1.0
        @test info[:beta_reason]==:nonfinite_curvature
        @test get(info,:beta_clipped,nothing)===false
        # The current scale deliberately differs from the configured initial scale.
        chosen,info=P._spectral_beta(config,0.125,prob,x,x,
            [big(1)//big(1)],data,P.EvalLedger())
        @test chosen==0.25
        @test !info[:beta_clipped]
        for (ss,sy) in ((0.0,1.0),(1.0,0.0),(-1.0,1.0),(1.0,-1.0))
            chosen,info=P._spectral_choice(config,0.125,ss,sy)
            @test chosen==0.25
            @test info[:beta_reason]==:nonpositive_curvature
            @test !info[:beta_clipped]
        end
        capped=P2Config(beta_rule=:spectral,beta=.125,beta_max=.25)
        chosen,info=P._spectral_choice(capped,.2,0.0,0.0)
        @test chosen==.25
        @test info[:beta_clipped]
        for (ss,sy) in ((NaN,1.0),(1.0,NaN),(Inf,1.0),(1.0,-Inf))
            chosen,info=P._spectral_choice(config,.125,ss,sy)
            @test chosen===.125
            @test info[:beta_reason]==:nonfinite_curvature
            @test !info[:beta_clipped]
        end
        for (ss,sy,want,clipped) in ((1.0,4.0,.25,false),(1.0,1e8,config.beta_min,true),
                (1e8,1.0,config.beta_max,true))
            chosen,info=P._spectral_choice(config,.125,BigFloat(ss),BigFloat(sy))
            @test chosen==want
            @test info[:beta_reason]==:spectral
            @test info[:beta_clipped]==clipped
        end
    end
    @testset "Certified native model skips a provably unnecessary reference" begin
        result=solve_p2(prob,x;config=P2Config(beta=.25,maxiter=0),track=true)
        @test result.flag==:fail_maxit
        @test [r[:phase] for r in result.metrics[:model_problems_detail]]==[:native]
        @test result.metrics[:model_solves]==1
        @test result.metrics[:assessment_solves]==0
        @test get(result.metrics,:assessment_skips,-1)==1
        @test result.metrics[:certificate_iterate]===nothing
        @test result.metrics[:crit_upper]===nothing
        @test result.metrics[:g_evals_at_rejected_trials]==0
        @test !result.metrics[:certificate_current]
        skip=only(result.metrics[:assessment_skip_records])
        @test skip[:k]==0 && skip[:beta]==.25
        @test Set(keys(skip))==Set((:k,:beta,:upper,:lower,:tolerance))
        @test get(skip,:upper,nothing)==only(result.metrics[:model_problems_detail])[:upper]
        @test P._comparator_skip_valid(skip;configured_tolerance=1e-6)
        @test P._exact_rational(skip[:lower])>P._exact_rational(skip[:tolerance])
        @test result.metrics[:time_assess]==0
        @test result.metrics[:model_calls]==length(result.metrics[:model_calls_detail])
    end
    @testset "The outward lower-bound test is strict and compares exact numbers" begin
        for beta in (.25,1.0,4.0,3//1)
            lower=P._reference_criticality_lower(big(-1),beta)
            exact=min(big(1)//big(1),inv(P._exact_rational(beta)))
            @test P._exact_rational(lower)<=exact
            @test !P._assessment_unnecessary(lower,exact)
            @test !P._assessment_unnecessary(lower,lower)
            @test P._assessment_unnecessary(lower,prevfloat(lower))
            @test !P._assessment_unnecessary(lower,nextfloat(lower))
        end
        @test P._assessment_unnecessary(big(1),1-big(1)//big(2)^300)
        for tolerance in (.5,prevfloat(.5),nextfloat(.5))
            result=solve_p2(prob,x;config=P2Config(beta=.25,maxiter=0,tolerance=tolerance))
            @test result.flag==:fail_maxit
            @test result.metrics[:assessment_skips]==(tolerance<.5 ? 1 : 0)
            @test result.metrics[:assessment_solves]==(tolerance<.5 ? 0 : 1)
        end
    end
    @testset "Skipped references still produce a terminal reference certificate" begin
        progress=Tuple[]
        result=solve_p2(prob,x;config=P2Config(beta=.5,maxiter=4),track=true,
            callback=(args...)->push!(progress,args))
        @test result.flag==:success
        @test result.iterations==1
        @test result.metrics[:assessment_skips]==1
        @test result.metrics[:assessment_solves]==1
        @test [r[:phase] for r in result.metrics[:model_problems_detail]]==
            [:native,:native,:assessment]
        @test result.metrics[:certificate_iterate]==1
        @test result.metrics[:certificate_current]
        @test result.metrics[:certificate_point][:z]==result.x.z
        @test result.metrics[:crit_upper]<=1e-6
        @test length(progress)==1
        @test isnan(only(progress)[2])
        @test last(result.history).values[:status]==:terminal
        @test last(result.history).k==1
    end
    @testset "The beta=1 solve and hard invocation cap are preserved" begin
        ordinary=solve_p2(prob,x;config=P2Config(maxiter=0),track=true)
        @test ordinary.flag==:fail_maxit
        @test ordinary.metrics[:assessment_solves]==0
        @test ordinary.metrics[:assessment_skips]==0
        @test ordinary.metrics[:certificate_iterate]==0
        @test ordinary.metrics[:certificate_current]
        critical=ProductPoint(zeros(2),zeros(2))
        for beta in (1.0,.25)
            capped=solve_p2(prob,critical;config=P2Config(beta=beta,maxcalls=1))
            @test capped.flag==(beta==1 ? :success : :fail_maxsolves)
            @test capped.metrics[:model_calls]==1
            @test capped.metrics[:assessment_solves]==0
            @test capped.metrics[:assessment_skips]==0
        end
    end
    @testset "A retained earlier reference is identified as stale" begin
        progress=Tuple[]
        result=solve_p2(spectral_repair_fixture(rho=1.0),x;
            config=P2Config(beta=.125,beta_rule=:last_step,tolerance=.08,maxiter=2),
            callback=(args...)->push!(progress,args))
        @test result.flag==:fail_maxit
        @test result.iterations==2
        @test result.metrics[:assessment_solves]==1
        @test result.metrics[:assessment_skips]==2
        @test result.metrics[:certificate_iterate]==0
        @test !result.metrics[:certificate_current]
        @test result.metrics[:certificate_point][:z]==x.z
        @test result.metrics[:certificate_point][:z]!=result.x.z
        @test length(progress)==2
        @test isfinite(progress[1][2])
        @test isnan(progress[2][2])
    end
    @testset "A reference success can rescue a native certificate failure" begin
        function fail_native(prob,x;ledger,kwargs...)
            cert=solve_model(prob,x;ledger,kwargs...)
            ledger.model_context[:phase]==:native && (cert.status=:fail_inner_certificate)
            cert
        end
        critical=ProductPoint(zeros(2),zeros(2))
        result=P._solve_p2(prob,critical;config=P2Config(beta=.25),track=true,
            model_solve_fn=fail_native)
        @test result.flag==:success
        @test result.iterations==0
        @test result.metrics[:model_solves]==1
        @test result.metrics[:assessment_solves]==1
        @test result.metrics[:assessment_skips]==0
        @test result.metrics[:certificate_iterate]==0
        @test result.metrics[:certificate_current]
        @test result.metrics[:vnorm_final]===nothing
        @test result.metrics[:crit_upper]<=1e-6
        @test last(result.history).values[:status]==:terminal
        notcritical=P._solve_p2(prob,x;config=P2Config(beta=.25),
            model_solve_fn=fail_native)
        @test notcritical.flag==:fail_inner_certificate
        @test notcritical.metrics[:assessment_solves]==1
        @test notcritical.metrics[:assessment_skips]==0
    end
    @testset "A reference success can rescue a native generator exception" begin
        function throw_native(prob,x;ledger,kwargs...)
            if ledger.model_context[:phase]==:native
                P._begin_model_call!(ledger)
                error("native generator fixture failure")
            end
            solve_model(prob,x;ledger,kwargs...)
        end
        critical=ProductPoint(zeros(2),zeros(2))
        result=P._solve_p2(prob,critical;config=P2Config(beta=.25),track=true,
            model_solve_fn=throw_native)
        @test result.flag==:success
        @test result.metrics[:model_calls]==2
        @test result.metrics[:assessment_solves]==1
        @test result.metrics[:assessment_skips]==0
        @test result.metrics[:certificate_iterate]==0
        @test all(e[:status]!=:started for e in result.metrics[:model_calls_detail])
        @test result.metrics[:time_model]>=0 && result.metrics[:time_assess]>=0
        @test [e[:problem_id] for e in result.metrics[:model_calls_detail]]==[1,2]
        noncritical=P._solve_p2(prob,x;config=P2Config(beta=.25),model_solve_fn=throw_native)
        @test noncritical.flag==:numerical_error
        @test noncritical.metrics[:assessment_solves]==1
        @test occursin("native generator fixture failure",noncritical.metrics[:termination_reason])
        unchanged=P._solve_p2(prob,critical;config=P2Config(beta=1.0),
            model_solve_fn=throw_native)
        @test unchanged.flag==:numerical_error
        @test unchanged.metrics[:assessment_solves]==0
        capped=P._solve_p2(prob,critical;config=P2Config(beta=.25,maxcalls=1),
            model_solve_fn=throw_native)
        @test capped.flag==:fail_maxsolves
        @test capped.metrics[:model_calls]==1
        @test capped.metrics[:assessment_solves]==0
    end
    @testset "Robust initial support remains primary and respects inclusive budgets" begin
        poly=SupportPolytope(zeros(0,2),[.1,.2],Float64[])
        robust=spectral_repair_fixture(polytopes=[poly])
        elapsed_ticks=Ref(UInt64(0))
        charged=Ref(false)
        clock=()->elapsed_ticks[]
        hook=(phase,z)->begin
            if phase==:model_base && !charged[]
                charged[]=true
                elapsed_ticks[]=UInt64(250_000_000)
            end
        end
        result=solve_p2(robust,x;config=P2Config(beta=.25,maxiter=0,time_limit=30.0),
            clock,penalty_hook=hook)
        @test result.flag==:fail_maxit
        @test charged[]
        @test result.metrics[:assessment_skips]==1
        @test result.metrics[:time_model]>=.25
        @test result.metrics[:time_assess]==0
        @test result.cpu_time>=.25
        @test result.metrics[:g_evals_at_rejected_trials]==0
        @test all(e[:phase]!=:trial for e in result.metrics[:support_calls_detail])
        @test all(e[:status]!=:started for e in result.metrics[:support_calls_detail])
        @test all(e[:status]!=:started for e in result.metrics[:model_calls_detail])
        expired=Ref(false)
        limited=solve_p2(robust,x;config=P2Config(beta=.25,time_limit=.5),
            clock=()->(expired[] ? UInt64(1_000_000_000) : UInt64(0)),
            penalty_hook=(phase,z)->(phase==:model_base && (expired[]=true)))
        @test limited.flag==:fail_time
        @test limited.iterations==0
        @test limited.metrics[:assessment_solves]==0
        @test limited.metrics[:time_assess]==0
        @test limited.metrics[:budget_checkpoint]==:initial_support
        @test limited.metrics[:time_model]>=.5
        @test all(e[:status]!=:started for e in limited.metrics[:support_calls_detail])
    end
end
@testset "Reference skip bounds preserve higher-precision signs" begin
    P=ProxGradCMOPHM
    for (bits,offset) in ((136,130),(512,300))
        upper=setprecision(BigFloat,bits) do
            -BigFloat(1)+BigFloat(2)^(-offset)
        end
        for beta in (0.5,2.0,3//1)
            exact=min(big(1)//big(1),inv(P._exact_rational(beta)))*(-P._exact_rational(upper))
            lower=P._reference_criticality_lower(upper,beta)
            @test P._exact_rational(lower)<=exact
            @test !P._assessment_unnecessary(lower,exact)
        end
    end
    # A native certificate endpoint from a detected precision boundary.
    upper=setprecision(BigFloat,136) do
        -BigFloat(big"6646431372166061635582643152190841961247")/
            BigFloat(big"21778071482940061661655974875633165533184")
    end
    exact=-P._exact_rational(upper)
    lower=P._reference_criticality_lower(upper,0.5)
    @test P._exact_rational(lower)<=exact
    @test !P._assessment_unnecessary(lower,exact)
end
