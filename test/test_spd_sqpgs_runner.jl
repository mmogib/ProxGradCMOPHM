using Test, ProxGradCMOPHM
include(joinpath(@__DIR__,"..","analysis","SPDSQPBenchmark.jl"))
const SQB=SPDSQPBenchmark

@testset "Problem 4 SQP-GS inventory and portable input preparation" begin
    @test length(SQB.work_specs())==1920
    @test length(unique(w.setting.id for w in SQB.work_specs()))==16
    @test all(w->endswith(w.setting.id,"__spd_sqpgs_v1"),SQB.work_specs())
    @test SQB.run_args(["--database=fixture.sqlite"])["database"]=="fixture.sqlite"
    @test length(SQB.environment_metadata()["source_sha256"])==64
    mktempdir() do dir
        db=SQB.NR.open_results(joinpath(dir,"inputs.sqlite"))
        try
            item=first(SQB.work_specs())
            p,starts,coords=SQB.stored_case(db,item)
            @test length(starts)==5
            @test all(x->spd_feasible(p,x),starts)
            again=SQB.stored_case(db,item)
            @test SQB.PG.spd_data(again[1])==SQB.PG.spd_data(p)
            @test again[2]==starts && again[3]==coords
        finally
            SQB.NR.DBInterface.close!(db)
        end
    end
end

@testset "Problem 4 retains failures and resumes atomic terminal observations" begin
    mktempdir() do dir
        path=joinpath(dir,"fresh.sqlite")
        specs=SQB.work_specs(;cases=[(;n=3,m=2,loss=:likelihood,base_id=1)])[1:3]
        calls=String[];interrupt=Ref(true)
        function fake(p,x;setting,track)
            push!(calls,setting.id)
            length(calls)==2 && interrupt[] && throw(InterruptException())
            successful=length(calls)!=1
            make_result(converged=successful,iterations=0,f_evals=0,cpu_time=.1,x=x,
                flag=successful ? :local_threshold_met : :fail_inner_local,
                metrics=Dict{Symbol,Any}(:final_local_measure=>successful ? 5e-7 : nothing,
                    :final_local_beta=>1.,:final_local_source=>:local_beta_one))
        end
        options=(;specs,solve_fn=fake,warmup_fn=(;io)->nothing,
            metadata_fn=()->Dict("fixture"=>true),io=devnull)
        @test_throws InterruptException SQB.run_spd(path;options...)
        interrupt[]=false
        summary=SQB.run_spd(path;options...)
        @test summary["completed"]==2 && summary["skipped"]==1
        @test calls==[s.setting.base_setting for s in specs[[1,2,2,3]]]
        @test SQB.run_spd(path;options...)["skipped"]==3
        @test length(calls)==4
        db=SQB.NR.readonly_db(path)
        try
            @test SQB.NR.query_one(db,"SELECT count(*) AS n FROM runs")["n"]==3
            @test SQB.NR.query_one(db,"SELECT count(*) AS n FROM runs WHERE status='fail_inner_local'")["n"]==1
            @test SQB.NR.query_one(db,"SELECT count(*) AS n FROM runs WHERE final_crit_upper IS NOT NULL")["n"]==0
            @test SQB.NR.query_one(db,"SELECT name FROM sqlite_master WHERE name='spd_sqpgs_audits_v1'")===nothing
        finally
            SQB.NR.DBInterface.close!(db)
        end
    end
end
