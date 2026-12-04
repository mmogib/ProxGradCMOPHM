import JSON

@testset "Hyperbolic plane stored domains, projections and starts" begin
    for pat in ("DC","DH","DB","CH","CB","HB","DCH","DCB","DHB","CHB")
        p = plane_instance(pat,:squared,1)
        @test p.pattern == pat
        @test length(plane_starts(p)) == 5
        @test plane_starts(p)[1] == zeros(2)
        @test all(x -> plane_feasible(p,x), plane_starts(p))
        @test all(r -> .75 <= asinh(norm(r)) <= 2.5, p.anchors)
        @test all(k -> .5 <= k <= 2, p.kappa)
        @test allunique(values(p.seeds))
        @test all(>=(0),p.anchor_redraws)
        @test all(j -> p.anchor_redraws[j]==0,findall(c->c in ('D','C'),collect(pat)))
        @test asinh(norm(plane_starts(p)[2])) <= .4
        @test plane_data(p) == plane_data(plane_from_data(JSON.parse(JSON.json(plane_data(p)))))
        @test plane_starts(p) == plane_starts(plane_instance(pat,:squared,1))
        checks = plane_projection_checks(p)
        @test length(checks) == count(c -> c in ('H','B'),pat)
        for check in checks
            @test !isempty(check["active"])
            @test maximum(check["signed_slacks"]) <= 1e-12
            @test all(i -> abs(check["signed_slacks"][i]) <= 1e-12,check["active"])
            @test check["distance"] > 0
            i = check["objective"]
            a = p.anchors[i]
            if pat[i]=='H'
                n = [cos(p.theta[i]),sin(p.theta[i])]
                @test dot(a,n)>tanh(p.h[i])*sqrt(1+dot(a,a))
            else
                @test hyperbolic_distance(a,p.centers[i])>p.radius[i]
            end
        end
    end
    # A sector where either single-set projection violates the other set.
    p = PlaneProblem(;pattern="HB",anchors=[[4.,4.],[4.,-4.]],h=[.5,0.],
                     centers=[zeros(2),zeros(2)],radius=[0.,1.])
    for check in plane_projection_checks(p)
        @test check["active"] == [1,2]
        @test check["point"][1] ≈ cosh(1)*tanh(.5)
        @test sign(check["point"][2]) == sign(p.anchors[check["objective"]][2])
    end
    # Projection onto the intersection can leave the objective's own face inactive.
    a = sinh(3)*[.55,sqrt(1-.55^2)]
    p = PlaneProblem(;pattern="HB", anchors=[a,[4.,-4.]], h=[.5,0.],
                     centers=[zeros(2),zeros(2)],radius=[0.,1.])
    @test first(plane_projection_checks(p))["active"] == [2]
    oblique = PlaneProblem(;pattern="DH",anchors=[zeros(2),zeros(2)],h=[0.,.731],
        theta=[0.,1.137])
    setprecision(BigFloat,512) do
        h,t = BigFloat(oblique.h[2]),BigFloat(oblique.theta[2])
        n = [cos(t),sin(t)]
        @test plane_feasible(oblique,sinh(h-big"1e-25")*n;bits=256)
        @test !plane_feasible(oblique,sinh(h+big"1e-25")*n;bits=256)
    end
end

@testset "Hyperbolic plane values, derivatives and transport" begin
    for loss in (:squared,:cauchy)
        p = plane_instance("DC",loss,2)
        x = plane_starts(p)[3]
        d = [.6,-.8]
        G = plane_gradients(p,x)
        S = plane_subgradients(p,x)
        @test size(G) == size(S) == (2,2)
        v = plane_bounds(p,x;bits=128)
        @test all(t -> t[1]<=t[2],v.smooth)
        @test all(t -> t[1]<=t[2],v.support)
        vb(t) = plane_bounds(p,plane_step(x,d,t);bits=128)
        plus,minus = vb(1e-6),vb(-1e-6)
        for i in eachindex(p.kappa)
            df = Float64(plus.smooth[i][1]-minus.smooth[i][1])/2e-6
            dg = Float64(plus.support[i][1]-minus.support[i][1])/2e-6
            @test dot(d,G[:,i]) ≈ df rtol=1e-7 atol=1e-8
            @test dot(d,S[:,i]) ≈ df+dg rtol=1e-7 atol=1e-8
        end
        @test plane_subgradients(p,p.centers[1])[:,1] == plane_gradients(p,p.centers[1])[:,1]
        @test isempty(plane_bounds(p,x;component=1,smooth=false).smooth)
        @test length(plane_bounds(p,x;component=1,support=false).smooth) == 1
        y = plane_endpoint(plane_step(x,d,.125))
        transported = plane_spectral_pair(p,x,y,G,plane_gradients(p,y),[.4,.6])
        @test transported[1] ≈ .125^2
        @test isfinite(transported[2])
        liu = plane_liu_info(p,x)
        @test liu.l >= (101//100)*max(1,liu.L)
        @test liu.f_evals == liu.g_evals == (loss==:squared ? 2 : 0)
        if loss==:cauchy
            @test liu.L == 2maximum(p.kappa)
        end
    end
    diagnostic = plane_two_minimizer()
    @test diagnostic.diagnostic
    @test plane_starts(diagnostic) == [zeros(2)]
    @test plane_gradients(diagnostic,zeros(2)) ≈ [-3. -3.; 0. 0.]
    @test plane_feasible(diagnostic,[sinh(.999),0.])
    @test !plane_feasible(diagnostic,[sinh(1.001),0.])
    far = plane_step(zeros(2),[-1.,0.],900.)
    f = plane_bounds(diagnostic,far;bits=128,support=false).smooth
    @test f[1][1] <= 903^2//2 <= f[1][2]
    @test f[1][2]-f[1][1] < 1e-16
    direction = setprecision(BigFloat,512) do
        [one(BigFloat)+big"1e-100",zero(BigFloat)]
    end
    trial = plane_step(zeros(2),direction,1;bits=128)
    @test trial.direction == direction
    @test plane_endpoint(trial) isa Vector{BigFloat}
end

@testset "Trial bounds include the exact and stored objective values" begin
    p = plane_instance("DC",:cauchy,2)
    x,d,t = [.3,.4],[.67,-.82],.3
    trial = plane_step(x,d,t;bits=128)
    enclosure = plane_bounds(p,trial;bits=512)
    setprecision(BigFloat,768) do
        exact = hyperbolic_exp(BigFloat.(x),BigFloat.(d),BigFloat(t))
        stored = plane_endpoint(trial)
        @test maximum(abs,exact-stored)>big"1e-45"
        for point in (exact,stored), i in 1:2
            a = hyperbolic_distance(point,BigFloat.(p.anchors[i]))
            b = hyperbolic_distance(point,BigFloat.(p.centers[i]))
            f = BigFloat(p.kappa[i])*log1p(a^2)
            g = BigFloat(p.lambda[i])*(i==1 ? b : cosh(b)-1)
            @test enclosure.smooth[i][1]<=f<=enclosure.smooth[i][2]
            @test enclosure.support[i][1]<=g<=enclosure.support[i][2]
        end
    end
end
