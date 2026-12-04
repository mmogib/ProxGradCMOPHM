import JSON
using LinearAlgebra, Random

@testset "SPD orthonormal coordinates and affine-invariant geodesics" begin
    X = [1.25 .12 .04; .12 .96 -.06; .04 -.06 .82]
    V = [.17 -.42 .06; -.42 -.12 .31; .06 .31 .07]
    U = [-.11 .13 -.31; .13 .14 .02; -.31 .02 .09]
    x,v,u = spd_pack(X),spd_pack(V),spd_pack(U)
    @test v ≈ vcat(diag(V),sqrt(2)*[V[1,2],V[1,3],V[2,3]])
    @test spd_unpack(x,3) ≈ X
    @test dot(u,v) ≈ dot(U,V)
    @test_throws DimensionMismatch spd_unpack([1.,2.])
    @test spd_step(x,v,0) == x
    y = spd_endpoint(spd_step(x,v,.45))
    @test y isa Vector{BigFloat}
    @test y == BigFloat.(Float64.(y))
    Y = spd_unpack(y)
    @test Y ≈ sqrt(X)*exp(.45V)*sqrt(X) atol=1e-13
    @test Float64.(spd_log(x,y)) ≈ .45v atol=1e-13
    # Independent ambient formula P(U) = E U E', E = principal sqrt(Y/X).
    E = real.(sqrt(Y/X))
    translated = spd_transport(x,y,u)
    expected = inv(sqrt(Y))*E*sqrt(X)*U*sqrt(X)*E'*inv(sqrt(Y))
    @test spd_unpack(translated) ≈ expected atol=1e-13
    @test Float64.(spd_transport(y,x,translated)) ≈ u atol=1e-13
    @test dot(spd_transport(x,y,v),translated) ≈ dot(v,u) atol=1e-13
    @test Float64.(spd_log(y,x)) ≈ -.45 .* Float64.(spd_transport(x,y,v)) atol=1e-13
end

@testset "SPD objectives, derivatives, regional scaling and original box" begin
    X = [1.2 .11 .03; .11 .84 -.07; .03 -.07 1.15]
    S = [.67 .05 -.03; .05 1.33 .12; -.03 .12 2.21]
    x = spd_pack(X)
    v = [.12,-.18,.04,.35,-.22,.1]
    for loss in (:likelihood,:frobenius)
        p = SPDProblem(;Si=[S,X],loss)
        fg = spd_bounds(p,x)
        expected = loss==:likelihood ? logdet(X)+tr(X\S) : norm(X-S)^2/2
        @test Float64(fg.smooth[1][1]) ≈ expected
        @test Float64(fg.support[1][1]) ≈ p.lambda[1]*norm(log(X))
        @test all(b -> b[1]==b[2],vcat(fg.smooth,fg.support))
        @test isempty(spd_bounds(p,x;smooth=false).smooth)
        @test spd_bounds(p,x;component=2,support=false).smooth == fg.smooth[2:2]
        G,B = spd_gradients(p,x),spd_penalty_gradients(p,x)
        @test size(G) == size(B) == (6,2)
        @test iszero(spd_penalty_gradients(p,spd_pack(p.Xref)))
        h = 1e-5
        plus,minus = (spd_bounds(p,spd_step(x,v,t)) for t in (h,-h))
        for i in 1:2
            @test dot(v,G[:,i]) ≈ (plus.smooth[i][1]-minus.smooth[i][1])/(2h) atol=1e-8
            @test dot(v,B[:,i]) ≈ (plus.support[i][1]-minus.support[i][1])/(2h) atol=1e-9
        end
        y = spd_step(x,v,.07)
        w = [.35,.65]
        newG = spd_gradients(p,y)
        s = -spd_log(y,x)
        ss,sy = spd_spectral_pair(p,x,y,G,newG,w)
        @test ss ≈ .07^2*dot(v,v) atol=1e-14
        @test sy ≈ dot(s,newG*w-spd_transport(x,y,G*w)) atol=1e-14
        liu = spd_liu_info(p,x)
        maxnorm = maximum(opnorm,p.Si)
        @test liu.L ≈ (loss==:likelihood ? maxnorm/.5 : 8+2maxnorm)
        @test Rational{BigInt}(liu.l) >= (101//100)*Rational{BigInt}(max(1.,liu.L))
        @test liu.matrix_norm_evals == 2
        box(a,b) = spd_pack(Diagonal([a,1.,b]))
        @test spd_feasible(p,box(.5-2e-10,2+2e-10))
        @test !spd_feasible(p,box(.5-2e-9,2.))
        @test !spd_feasible(p,box(.5,2+2e-9))
        @test !spd_feasible(p,fill(NaN,6))
        @test all(b -> b==(Inf,Inf),spd_bounds(p,box(.4,1.5)).support)
        activity = spd_activity(p,box(.5+3e-7,2-6e-7))
        @test activity.lower_active && activity.upper_active
        @test activity.max_violation == 0
        @test activity.eigenvalues ≈ [.5+3e-7,1.,2-6e-7]
        @test !spd_activity(p,box(.500002,1.9)).lower_active
        @test spd_activity(p,box(.49,2.05)).max_violation ≈ .05
    end
end

@testset "SPD common data, source covariance and portable archives" begin
    for n in (3,5), m in (2,3)
        p = spd_instance(n,m,:likelihood,2)
        q = spd_instance(n,m,:frobenius,2)
        @test p.Ci == q.Ci && p.Si == q.Si && p.seeds == q.seeds
        @test p.starts == q.starts && length(spd_starts(p)) == 5
        @test p.C0 ≈ Diagonal(exp.(range(log(.25),log(3.);length=n)))
        @test p.Xref == Matrix{Float64}(I,n,n)
        @test p.lambda == .01 .* collect(1:m)
        @test allunique(values(p.seeds)) && length(p.seeds) == 2m+5
        @test all(x -> spd_feasible(p,x),p.starts) && allunique(p.starts)
        @test all(s -> !isdiag(spd_unpack(s)),p.starts)
        for i in 1:m
            C = p.Ci[i]
            @test norm(log(inv(sqrt(p.C0))*C*inv(sqrt(p.C0)))) ≈ .15
            rng = Xoshiro(parse(UInt64,p.seeds["sample_$i"]))
            Y = cholesky(Symmetric(C)).L*randn(rng,n,100n)
            @test p.Si[i] ≈ Y*Y'/(100n) atol=2e-14
        end
        data = spd_data(p)
        @test spd_data(spd_from_data(JSON.parse(JSON.json(data)))) == data
        @test spd_data(spd_instance(n,m,:likelihood,2)) == data
        @test spd_instance(n,m,:likelihood,1).Si != spd_instance(n,m,:likelihood,3).Si
        bad = deepcopy(data)
        bad["starts"][1] = spd_pack(3*p.Xref)
        @test_throws ArgumentError spd_from_data(bad)
    end
    @test_throws ArgumentError spd_instance(3,2,:other,1)
    @test_throws ArgumentError spd_instance(3,2,:likelihood,0)
end
