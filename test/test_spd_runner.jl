@testset "SPD compact frontend is available" begin
    @test isfile(joinpath(@__DIR__,"..","analysis","SPDBenchmark.jl"))
end
if isfile(joinpath(@__DIR__,"..","analysis","SPDBenchmark.jl"))
    include(joinpath(@__DIR__,"..","analysis","SPDBenchmark.jl"))
    const SB=SPDBenchmark
    @testset "SPD work inventory and local result transactions" begin
        @test length(SB.case_specs())==24
        @test SB.run_args(["--database=fixture.sqlite"])["database"]=="fixture.sqlite"
        mktempdir() do dir
            db=SB.NR.open_results(joinpath(dir,"fixture.sqlite"))
            try
                SB.ensure_local_results!(db)
                p=spd_instance(3,2,:likelihood,1)
                coords=SB.store_case!(db,"fixture",p)
                @test SB.store_case!(db,"fixture",p)==coords
                tid=SB.EB.store_setting!(db,first(spd_settings()))
                session=SB.start_session!(db;metadata=Dict("fixture"=>true))
                result=make_result(converged=true,iterations=0,f_evals=0,cpu_time=.1,
                    x=first(spd_starts(p)),flag=:local_threshold_met,metrics=Dict{Symbol,Any}(
                    :final_local_measure=>5e-7,:final_local_source=>:local_beta_one,:final_local_beta=>1.,
                    :final_crit_reason=>"local value only; no global certificate"))
                SB.store_observation!(db,coords.instance_id,coords.start_ids[1],tid,session,result;
                    activity=spd_activity(p,result.x))
                stored=SB.NR.query_one(db,"SELECT * FROM runs")
                @test stored["status"]=="local_threshold_met"
                @test stored["final_crit_lower"]===stored["final_crit_upper"]===nothing
                @test stored["final_interval_json"]===nothing
                localrow=SB.NR.query_one(db,"SELECT * FROM local_results")
                @test localrow["measure"]==5e-7 && localrow["beta"]==1.
                @test_throws Exception SB.store_observation!(db,coords.instance_id,coords.start_ids[1],tid,session,result)
                @test SB.NR.query_one(db,"SELECT count(*) AS n FROM local_results")["n"]==1
                bad=make_result(converged=true,iterations=0,f_evals=0,cpu_time=.1,
                    x=result.x,flag=:success,metrics=Dict{Symbol,Any}(:final_crit_upper=>0.))
                @test_throws ArgumentError SB.store_observation!(db,coords.instance_id,coords.start_ids[2],tid,session,bad)
                SB.end_session!(db,session)
            finally
                SB.NR.DBInterface.close!(db)
            end
        end
    end
end
