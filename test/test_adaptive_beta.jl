@testset "Hyperbolic transport preserves tangent geometry" begin
    P=ProxGradCMOPHM
    for T in (Float64,BigFloat)
        a=T[0.2,-0.1]; b=T[-0.35,0.4]
        u=hyperbolic_frame(a)*T[0.7,-0.2]
        v=P.hyperbolic_transport(a,b,u)
        lorentz(x,y)=sum(x[1:end-1].*y[1:end-1])-x[end]*y[end]
        atol=T===Float64 ? 1e-13 : big"1e-60"
        @test abs(lorentz(v,hyperbolic_point(b)))<atol
        @test lorentz(v,v)≈lorentz(u,u) atol=atol
        @test P.hyperbolic_transport(b,a,v)≈u atol=atol
        @test P.hyperbolic_transport(a,a,u)==u
        r=T(0.7); dest=T[sinh(r),0]
        @test P.hyperbolic_transport(zeros(T,2),dest,T[1,0,0])≈T[cosh(r),0,sinh(r)] atol=atol
        @test P.hyperbolic_transport(zeros(T,2),dest,T[0,1,0])≈T[0,1,0] atol=atol
    end
end

@testset "Adaptive iterations freeze beta and retain reference assessment" begin
    P=ProxGradCMOPHM
    prob=P2Problem(:main,2,2,1,[zeros(2,3)],fill(1/3,3,1),[10.0],
        fill(big(0)//big(1),2,1),zeros(2,1),nothing,0.0,1.0,:squared,1.0,
        Dict{String,Any}())
    x=ProductPoint(zeros(2),[0.6,-0.4])
    for rule in (:last_step,:spectral)
        config=P2Config(beta_rule=rule,maxiter=12)
        result=solve_p2(prob,x;config,track=true)
        result.flag==:success || @info "adaptive fixture failure" rule reason=result.metrics[:termination_reason]
        @test result.flag==:success
        records=filter(r->get(r.values,:accepted,false),result.history)
        @test first(records).values[:beta]==1.0
        @test any(r->r.values[:beta]!=1.0,records)
        @test result.metrics[:assessment_solves]>0
        @test result.metrics[:time_beta]>=0
        @test result.metrics[:time_inclusive]>=result.cpu_time
        @test result.metrics[:crit_upper]<=config.tolerance
        @test result.metrics[:g_evals_at_rejected_trials]==0
        problems=result.metrics[:model_problems_detail]
        @test all(r->r[:beta]==1.0,filter(r->r[:phase]==:assessment,problems))
        for row in records
            k=row.k; values=row.values
            native=filter(r->r[:phase]==:native && r[:k]==k,problems)
            @test length(native)==1
            @test only(native)[:beta]==values[:beta]
            @test values[:beta_rule]==rule
            @test sum(values[:omega])==1
            @test config.beta_min<=values[:beta_next]<=config.beta_max
            if rule==:last_step
                @test values[:beta_next]==P._last_step_beta(values[:beta],values[:alpha],
                    config.gamma,config.beta_min,config.beta_max)
            end
            if values[:beta]!=1
                @test P._exact_rational(only(native)[:gap])<=
                    P._exact_rational(config.gap_rel)*(-P._exact_rational(only(native)[:upper]))
            end
        end
    end
    a=solve_p2(prob,x;config=P2Config(maxiter=12),track=true)
    b=solve_p2(prob,x;config=P2Config(beta_rule=:fixed,maxiter=12),track=true)
    @test a.x.z==b.x.z
    @test a.iterations==b.iterations
    @test a.metrics[:model_calls]==b.metrics[:model_calls]
    @test [get(r.values,:alpha,nothing) for r in a.history]==
        [get(r.values,:alpha,nothing) for r in b.history]
    @test a.metrics[:assessment_solves]==0
end

@testset "Adaptive beta settings and last-step rule" begin
    P=ProxGradCMOPHM
    @test P2Config().beta_rule==:fixed
    for rule in (:fixed,:last_step,:spectral)
        @test P2Config(beta_rule=rule).beta_rule==rule
    end
    for kwargs in ((beta_rule=:unknown,),(beta_min=0.0,),(beta_max=Inf,),
            (beta_min=2.0,beta_max=1.0,),
            (beta_rule=:last_step,beta=2.0,beta_max=1.0,))
        @test_throws ArgumentError P2Config(;kwargs...)
    end
    @test P._last_step_beta(1.0,1.0,0.5,1e-4,1e4)==2.0
    @test P._last_step_beta(1.0,0.125,0.5,1e-4,1e4)==0.125
    @test P._last_step_beta(1e-4,0.125,0.5,1e-4,1e4)==1e-4
    @test P._last_step_beta(1e4,1.0,0.5,1e-4,1e4)==1e4
end

@testset "Spectral beta uses transported smooth curvature" begin
    P=ProxGradCMOPHM
    prob=P2Problem(:main,2,2,1,[zeros(2,3)],fill(1/3,3,1),[10.0],
        fill(big(0)//big(1),2,1),zeros(2,1),nothing,0.0,1.0,:squared,1.0,
        Dict{String,Any}())
    x=ProductPoint([0.0,0.0],[0.3,-0.4])
    next=ProductPoint([0.0,0.0],[0.1,-0.2])
    config=P2Config(beta_rule=:spectral)
    G,h=smooth_gradients(prob,x)
    data=L1Model(G,h,prob.penalty,x.z,1.0)
    ledger=P.EvalLedger()
    beta,info=P._spectral_beta(config,config.beta,prob,x,next,[big(1)//big(1)],data,ledger)
    @test beta≈0.1
    @test info[:beta_reason]==:spectral
    @test info[:spectral_sy]>0
    @test ledger.counts[:grad_evals]==1
    @test ledger.counts[:g_evals]==0
    @test ledger.counts[:parallel_transport_calls]==1
    beta,info=P._spectral_beta(config,config.beta,prob,x,x,[big(1)//big(1)],data,P.EvalLedger())
    @test beta==config.beta/config.gamma
    @test info[:beta_reason]==:nonpositive_curvature
    for bound in (big"0.1",big"1e-1000",big"1e1000")
        precise=P2Config(beta_rule=:spectral,beta=bound,beta_min=bound,beta_max=bound)
        for point in (x,next)
            chosen,_=P._spectral_beta(precise,precise.beta,prob,x,point,[big(1)//big(1)],data,P.EvalLedger())
            @test precise.beta_min<=chosen<=precise.beta_max
            @test chosen==bound
        end
    end
    low=P2Config(beta_rule=:spectral,beta_min=0.2)
    high=P2Config(beta_rule=:spectral,beta=0.025,beta_max=0.05)
    @test first(P._spectral_beta(low,low.beta,prob,x,next,[big(1)//big(1)],data,P.EvalLedger()))==0.2
    @test first(P._spectral_beta(high,high.beta,prob,x,next,[big(1)//big(1)],data,P.EvalLedger()))==0.05
    weighted=P2Problem(:main,2,2,2,[zeros(2,3),zeros(2,3)],fill(1/3,3,2),[4.0,12.0],
        fill(big(0)//big(1),2,2),zeros(2,2),nothing,0.0,1.0,:squared,1.0,
        Dict{String,Any}())
    Gw,hw=smooth_gradients(weighted,x)
    wd=L1Model(Gw,hw,weighted.penalty,x.z,1.0)
    @test first(P._spectral_beta(config,config.beta,weighted,x,next,[big(1)//big(4),big(3)//big(4)],wd,
        P.EvalLedger()))≈0.1
    @test_throws ArgumentError P._spectral_beta(config,config.beta,weighted,x,next,
        [big(1)//big(2),big(1)//big(4)],wd,P.EvalLedger())
    calls=Ref(0)
    budget=P.EvalLedger(budget_check=()->begin
        calls[]+=1
        calls[]>1 && throw(P.ModelBudgetError(:fail_time,"spectral test deadline"))
    end)
    @test_throws P.ModelBudgetError P._spectral_beta(config,config.beta,prob,x,next,
        [big(1)//big(1)],data,budget)
    @test budget.counts[:grad_evals]==1
    @test budget.counts[:g_evals]==0
    nonconvex=P2Problem(:cauchy,2,2,1,[zeros(2,3)],fill(1/3,3,1),[1.0],
        fill(big(0)//big(1),2,1),zeros(2,1),nothing,0.0,1.0,:cauchy,1.0,
        Dict{String,Any}())
    a=ProductPoint([sinh(2.0),0.0],zeros(2))
    b=ProductPoint([sinh(2.1),0.0],zeros(2))
    Ga,ha=smooth_gradients(nonconvex,a)
    nd=L1Model(Ga,ha,nonconvex.penalty,a.z,1.0)
    nb,ni=P._spectral_beta(config,config.beta,nonconvex,a,b,[big(1)//big(1)],nd,P.EvalLedger())
    @test ni[:spectral_sy]<0
    @test nb==config.beta/config.gamma
    @test ni[:beta_reason]==:nonpositive_curvature
end

@testset "Adaptive controls retain fixed directions and exact flat traces" begin
    P=ProxGradCMOPHM
    prob=P2Problem(:main,2,2,1,[zeros(2,3)],fill(1/3,3,1),[10.0],
        fill(big(0)//big(1),2,1),fill(0.1,2,1),nothing,0.0,1.0,:squared,1.0,
        Dict{String,Any}())
    x=ProductPoint(zeros(2),[0.01,1.0])
    for rule in (:last_step,:spectral),control in (:N0,:N1,:N2,:N3)
        result=solve_p2(prob,x;config=P2Config(beta_rule=rule,control=control,maxiter=3),track=true)
        @test result.flag in (:success,:fail_maxit)
        @test result.metrics[:g_evals_at_rejected_trials]==0
        @test result.metrics[:beta_grad_evals]==(rule==:spectral ? result.iterations : 0)
        accepted=filter(h->get(h.values,:accepted,false),result.history)
        @test !isempty(accepted)
        row=first(accepted).values
        @test row[:alpha]<1
        @test iszero(row[:flat_endpoint_z1])
        @test row[:flat_next_z1]!=0
        @test P._exact_rational(row[:flat_next_z1])==
            (1-P._exact_rational(row[:alpha]))*P._exact_rational(row[:flat_z1])
        @test row[:flat_zero_endpoint_nonzero_next_count]>=1
        native=filter(r->r[:phase]==:native,result.metrics[:model_problems_detail])
        @test length(native)==length(unique(r[:k] for r in native))
    end
end
