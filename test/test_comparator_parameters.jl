@testset "Predecessor parameter prescriptions" begin
    P=ProxGradCMOPHM
    @test isdefined(P,:liu_parameter)
    if isdefined(P,:liu_parameter)
        x=ProductPoint(zeros(2),[1.0,0.0])
        function parameter_fixture(;loss=:squared,c=1.0,power=nothing,rho=2.0)
            P2Problem(:main,2,2,1,[zeros(2,3)],fill(1/3,3,1),[rho],
                fill(big(0)//big(1),2,1),zeros(2,1),power,0.0,1.0,loss,c,
                Dict{String,Any}())
        end
        for c in (0.25,1.0)
            result=liu_parameter(parameter_fixture(;loss=:cauchy,c),x)
            @test result.kind==:global_cauchy
            @test result.L>=2
            @test result.l>=2.02
            @test result.l>result.L
            @test result.inputs["cauchy_c"]==c
            @test length(result.inputs["component_bounds"])==1
        end
        squared=parameter_fixture()
        ledger=P.EvalLedger()
        result=liu_parameter(squared,x;ledger)
        @test result.kind==:regional
        @test result.l>result.L>=2
        @test result.inputs["energy_upper"]>=1
        @test result.inputs["segment_radius"]>
            result.inputs["base_radius"]>=sqrt(2)
        @test get(ledger.counts,:f_evals_scalar,0)>=1
        # This flat-only unit step has curvature rho=2 exactly; the bound
        # must dominate the actual smooth remainder as well as its enclosure.
        @test result.l>2
        singular=liu_parameter(parameter_fixture(;power=1.25),x)
        @test singular.l===nothing
        @test isinf(singular.L)
        @test singular.kind==:unavailable
        # The proof requires c<=3, including both prescribed Cauchy scales.
        @test_throws ArgumentError liu_parameter(parameter_fixture(;loss=:cauchy,c=4.0),x)
        setprecision(BigFloat,256) do
            between=BigFloat(1)+BigFloat(2)^(-60)
            rounded=P._parameter_float_up(between)
            @test rounded==nextfloat(1.0)
            @test P._exact_rational(rounded)>=P._exact_rational(between)
        end
        @test_throws ArgumentError P._parameter_float_up(Inf)
        @test_throws ArgumentError P._parameter_float_up(-1)
        @test_throws ArgumentError P._parameter_float_up(big(2)^2000)
    end
end
