using Test

@testset "Certified reciprocal-box reference solver is present" begin
    @test isfile(joinpath(@__DIR__,"..","analysis","SDFront.jl"))
end

if isfile(joinpath(@__DIR__,"..","analysis","SDFront.jl"))
    include(joinpath(@__DIR__,"..","analysis","SDFront.jl"))
    const SDF=SDFront
    function analytic_sd(;delta=0.)
        n=4; b=[Matrix{Float64}(I,n,n) for _=1:2]
        ProxGradCMOPHM._eu_problem(:SD,0,[1.,1.5,1.5,1.],fill(3.,n),b,
            0.,fill(2.,n),delta,nothing,delta,Matrix{Float64}(I,2,2))
    end
    @testset "Final-point epsilon repairs a near-feasible native candidate before fallback" begin
        p=analytic_sd()
        base=SDF.solve_sd(p;epsilon=5//1,gap_abs=1e-12,feasible_point=Rational{BigInt}.(p.upper))
        xx=SDF.read_exact.(base["point"])
        source=copy(xx);source[1]+=1//100
        source[4]=inv(inv(xx[1])+inv(xx[4])-inv(source[1]))
        native=copy(xx);native[1]-=1//big(10)^10
        candidate=(;point=native,mu=SDF.read_exact(base["dual_mu"]),
            raw_witness=[SDF.read_exact.(v) for v in base["raw_witness"]],
            native_status="INSUFFICIENT_PROGRESS",iterations=1)
        @test SDF._certify(p,candidate,(1,0),nothing,source,256)===nothing
        fallback=SDF._certify(p,merge(candidate,(;point=source)),(1,0),nothing,source,256)
        @test SDF.gap(fallback)>big"1e-7"
        calls=Ref(0)
        function near_feasible(p,w,e,T,seconds)
            calls[]+=1
            calls[]>1 && error("later candidate generation failed")
            candidate
        end
        result=try SDF.solve_sd(p;epsilon_point=source,candidate_fn=near_feasible) catch err
            @info "final-point epsilon rejection" reason=sprint(showerror,err)
            nothing
        end
        @test result!==nothing
        if result!==nothing
            @test SDF.verify_certificate(p,result) && SDF.gap(result)<=big"1e-7"
            @test SDF.read_exact.(result["epsilon_point"])==source
            @test calls[]==1
        end
        for anchor in (Rational{BigInt}.(p.upper),Rational{BigInt}.(p.lower))
            calls[]=0
            hinted=SDF.solve_sd(p;epsilon_point=source,feasible_point=anchor,candidate_fn=near_feasible)
            @test SDF.verify_certificate(p,hinted) && SDF.gap(hinted)<=big"1e-7"
            @test SDF.read_exact.(hinted["epsilon_point"])==source
            @test calls[]==1
        end
    end
    @testset "Tight rational epsilon retains original-data feasibility" begin
        q=analytic_sd(;delta=.5)
        A=[5. -5. 0. 0.;1. 1. 0. 0.;0. 0. 1. 0.;0. 0. 0. 1.]
        p=ProxGradCMOPHM._eu_problem(:SD,0,q.lower,q.upper,
            [Matrix{Float64}(I,4,4),Matrix(transpose(inv(A)))],0.,fill(2.,4),.5,nothing,.5,q.weights)
        m=SDF.solve_sd(p;weights=(0,1))
        epsilon=SDF.read_exact(m["objective_bounds"][2][2])+1//big(10)^9
        anchor=SDF.read_exact.(m["point"])
        r=try SDF.solve_sd(p;epsilon,feasible_point=anchor) catch err
            @info "tight epsilon rejection" reason=sprint(showerror,err)
            nothing
        end
        @test r!==nothing
        if r!==nothing
            @test SDF.verify_certificate(p,r) && SDF.gap(r)<=big"1e-7"
            @test last(SDF.objective_bounds(p,SDF.point(r))[2])<=epsilon
            @test SDF.read_exact(r["epsilon"])==epsilon
        end
        for slack in (1//big(10)^6,1//big(10)^12)
            e=SDF.read_exact(m["objective_bounds"][2][2])+slack
            adjacent=SDF.solve_sd(p;epsilon=e,feasible_point=anchor)
            @test SDF.verify_certificate(p,adjacent) && SDF.gap(adjacent)<=big"1e-7"
            @test last(SDF.objective_bounds(p,SDF.point(adjacent))[2])<=e
        end
        @test_throws ArgumentError SDF.solve_sd(p;epsilon,feasible_point=fill(100//1,4))
        inadequate(p,w,e,T,seconds)=(;point=Rational{BigInt}.(p.lower),mu=0//1,
            raw_witness=[fill(0//big(1),4) for _=1:2],native_status="SOLVED",iterations=1)
        @test_throws ErrorException SDF.solve_sd(p;epsilon,feasible_point=anchor,
            candidate_fn=inadequate,time_limit=2.)
    end
    @testset "Optional endpoint refinement retains a valid requested-gap certificate" begin
        p=analytic_sd();calls=Ref(0)
        function plateau(p,w,e,T,seconds)
            calls[]+=1
            calls[]>2 && error("simulated later backend failure")
            offset=calls[]==1 ? 1//big(10)^9 : 1//big(10)^10
            (;point=Rational{BigInt}.(p.upper).-offset,mu=0//1,
                raw_witness=[fill(0//big(1),4) for _=1:2],
                native_status="INSUFFICIENT_PROGRESS",iterations=1)
        end
        result=try SDF.solve_sd(p;weights=(0,1),candidate_fn=plateau) catch; nothing end
        @test result!==nothing
        if result!==nothing
            @test SDF.verify_certificate(p,result)
            @test big"1e-18"<SDF.gap(result)<=big"1e-7"
            @test result["preferred_gap_met"]==false
            @test SDF.read_exact(result["point"][1])==3-1//big(10)^10
        end
        function inadequate(p,w,e,T,seconds)
            (;point=Rational{BigInt}.(p.upper).-1//100,mu=0//1,
                raw_witness=[fill(0//big(1),4) for _=1:2],native_status="SOLVED",iterations=1)
        end
        @test_throws ErrorException SDF.solve_sd(p;weights=(0,1),candidate_fn=inadequate)
    end
    @testset "Independent global certificates for analytic SD epsilon problems" begin
        p=analytic_sd()
        end1=SDF.solve_sd(p;weights=(1,0))
        end2=SDF.solve_sd(p;weights=(0,1))
        @test SDF.certified(end1) && SDF.certified(end2)
        @test SDF.point(end1)≈p.lower atol=1e-6
        @test SDF.point(end2)≈p.upper atol=1e-6
        @test SDF.read_exact(end2["gap"])<=1//big(10)^18
        range_bounds=SDF.front_range_bounds(p,end1,end2)
        exact_range=6+3sqrt(big(2))
        @test range_bounds[1]<=exact_range<=range_bounds[2]
        a=SDF.solve_sd(p;epsilon=5//1)
        b=SDF.solve_sd(p;epsilon=4//1)
        for r in (end1,end2,a,b)
            @test 0<=SDF.gap(r)<=big"1e-7"
            @test SDF.verify_certificate(p,r)
        end
        @test last(SDF.objective_bounds(p,SDF.point(a))[2])<=5
        @test first(SDF.objective_bounds(p,SDF.point(a))[1]) < last(SDF.objective_bounds(p,SDF.point(b))[1])
        corrupt=deepcopy(a);corrupt["point"][1]=SDF.exact_json(100//1)
        @test !SDF.verify_certificate(p,corrupt)
        corrupt=deepcopy(a);corrupt["objective_bounds"][1]=SDF.exact_json.([0,0])
        @test !SDF.verify_certificate(p,corrupt)
        at_point=SDF.solve_sd(p;epsilon_point=SDF.point(a))
        @test SDF.verify_certificate(p,at_point) && SDF.gap(at_point)<=big"1e-7"
        @test_throws ArgumentError SDF.front_range_bounds(p,a,end2)
        @test_throws ArgumentError SDF.solve_sd(p;epsilon=0//1,time_limit=2.)
    end
    @testset "Original support matrices participate in front certificates" begin
        p=analytic_sd(;delta=.03)
        r=SDF.solve_sd(p;epsilon=5//1)
        @test SDF.verify_certificate(p,r)
        @test SDF.gap(r)<=big"1e-7"
        altered=deepcopy(r);altered["raw_witness"][1][1]=SDF.exact_json(1e12)
        @test !SDF.verify_certificate(p,altered)
        # The second objective has an interior minimizer at this larger penalty.
        q=analytic_sd(;delta=.5)
        m=SDF.solve_sd(q;weights=(0,1))
        r=SDF.solve_sd(q;epsilon_point=SDF.point(m),time_limit=90.)
        @test SDF.verify_certificate(q,r) && SDF.gap(r)<=big"1e-7"
        # A support kink couples the first two coordinates at the F2 minimum.
        A=[5. -5. 0. 0.;1. 1. 0. 0.;0. 0. 1. 0.;0. 0. 0. 1.]
        coupled=ProxGradCMOPHM._eu_problem(:SD,0,q.lower,q.upper,
            [Matrix{Float64}(I,4,4),Matrix(transpose(inv(A)))],0.,fill(2.,4),.5,nothing,.5,q.weights)
        m=SDF.solve_sd(coupled;weights=(0,1),time_limit=90.)
        r=SDF.solve_sd(coupled;epsilon_point=SDF.point(m),time_limit=90.)
        @test SDF.verify_certificate(coupled,r) && SDF.gap(r)<=big"1e-7"
    end
end
