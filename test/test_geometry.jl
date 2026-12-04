using Manifolds
import IntervalArithmetic as IA

@testset "Canonical hyperbolic geometry" begin
    for d in (2,5,10)
        s = collect(range(-0.1,0.2; length=d))
        xi = collect(range(0.02,0.04; length=d))
        y, B = hyperbolic_point(s), hyperbolic_frame(s)
        J = Diagonal(vcat(ones(d),-1.0))
        @test dot(y,J*y) ≈ -1 atol=1e-13
        @test B'*J*B ≈ Matrix{Float64}(I,d,d) atol=1e-13
        @test B'*J*y ≈ zeros(d) atol=1e-13
        target = hyperbolic_exp(s,xi)
        @test hyperbolic_distance(s,target) ≈ norm(xi) atol=2e-13
        @test B'*J*hyperbolic_log(s,target) ≈ xi atol=2e-13
        M = Manifolds.Hyperbolic(d)
        @test Manifolds.distance(M,y,hyperbolic_point(target)) ≈
              hyperbolic_distance(s,target) atol=3e-13
        @test Manifolds.exp(M,y,B*xi) ≈ hyperbolic_point(target) atol=3e-13
        @test hyperbolic_exp(s,zeros(d)) == s
        @test hyperbolic_log(s,s) == zeros(d+1)
    end
    x = ProductPoint([0.1,0.2],[1.0,0.0])
    target = product_step(x,[0.01,-0.02],[-0.2,0.3],0.5)
    @test Rational{BigInt}(target.z[1]) ==
          Rational{BigInt}(x.z[1])+Rational{BigInt}(0.5)*Rational{BigInt}(-0.2)
    @test all(isfinite,target.s)
    @test hyperbolic_distance([0.0,0.0],hyperbolic_exp_origin([1e-14,0.0])) ≈ 1e-14
    for bits in (53,128,256)
        setprecision(BigFloat,max(128,bits)) do
            T = bits==53 ? Float64 : BigFloat
            s = [IA.interval(T,0.1),IA.interval(T,0.2)]
            a = [IA.interval(T,0.11),IA.interval(T,0.18)]
            r = hyperbolic_distance(s,a)
            exact = setprecision(BigFloat,512) do
                hyperbolic_distance(BigFloat[0.1,0.2],BigFloat[0.11,0.18])
            end
            @test IA.inf(r) <= exact <= IA.sup(r)
            @test IA.isguaranteed(r)
        end
    end
end

@testset "High precision endpoint extraction preserves exact bounds" begin
    P=ProxGradCMOPHM
    lo,hi=setprecision(BigFloat,1024) do
        BigFloat(1)-BigFloat(2)^(-800),BigFloat(1)+BigFloat(2)^(-800)
    end
    enclosure=setprecision(BigFloat,1024) do
        IA.interval(BigFloat,lo,hi)
    end
    extracted=P._bounds(enclosure)
    expected_lo=(big(2)^800-1)//big(2)^800
    expected_hi=(big(2)^800+1)//big(2)^800
    @test P._exact_rational(extracted[1])==expected_lo
    @test P._exact_rational(extracted[2])==expected_hi
    @test precision(extracted[1])==1024
    lower=setprecision(BigFloat,1024) do
        -BigFloat(1e-6)-BigFloat(2)^(-800)
    end
    @test !P._criticality_success(lower,1e-6)
    @test P._criticality_success(-BigFloat(1e-6),1e-6)
    upper=setprecision(BigFloat,1024) do
        -BigFloat(1)+BigFloat(2)^(-800)
    end
    @test !P._relative_gap_ok(BigFloat(.01),upper,.01)
    @test P._exact_rational(P._negate_bound(lower))==
        Rational{BigInt}(1e-6)+1//big(2)^800
    x=ProductPoint(BigFloat[0,0],[hi,lo])
    moved=product_step(x,BigFloat[0,0],[lo,hi],.5;bits=128)
    @test P._exact_rational(moved.z[1])==expected_hi+expected_lo/2
    @test P._exact_rational(moved.z[2])==expected_lo+expected_hi/2
end
