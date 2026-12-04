@testset "Fresh-copy timing and unchanged measurement boundaries" begin
    P=ProxGradCMOPHM
    @test P.experiment_batch_copies(.25)==4
    @test P.experiment_batch_copies(1.0)==1
    @test_throws ArgumentError P.experiment_batch_copies(0.0)
    clock_value=Ref(UInt64(0)); cpu=Ref(0.0)
    clock=()->clock_value[]
    cpu_clock=()->cpu[]
    point=ProductPoint(zeros(1),[1.0])
    identities=UInt[]
    function fake(problem,x;config,track)
        push!(identities,objectid(x.z))
        @test x.z==[1.0]
        x.z[1]=99.0
        clock_value[]+=UInt64(100_000_000); cpu[]+=.05
        make_result(converged=true,iterations=0,f_evals=1,cpu_time=.08,x=x,flag=:success,
            metrics=Dict(:time_inclusive=>.1,:time_assess=>.02,:time_certify=>.01))
    end
    measured=P.experiment_measure(fake,nothing,point,P2Config();copies=3,clock,cpu_clock,
        compile_clock=()->(UInt64(0),UInt64(0)))
    @test measured.outer_total_seconds≈.3
    @test measured.outer_seconds≈.1
    @test measured.primary_seconds≈.08
    @test measured.inclusive_seconds≈.1
    @test measured.process_cpu_seconds≈.05
    @test measured.copies==3 && length(measured.results)==3
    @test length(unique(identities))==3
    @test point.z==[1.0]
    @test all(r.error===nothing for r in measured.results)
end
