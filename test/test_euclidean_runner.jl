using Test
using ProxGradCMOPHM

@testset "Euclidean compact runner is available" begin
    @test isfile(joinpath(@__DIR__,"..","analysis","EuclideanBenchmark.jl"))
end
if isfile(joinpath(@__DIR__,"..","analysis","EuclideanBenchmark.jl"))
    include(joinpath(@__DIR__,"..","analysis","EuclideanBenchmark.jl"))
    const EB = EuclideanBenchmark
    @testset "Fixed scalarization grids and explicit CLI" begin
        @test length(EB.scalarization_weights(:JOS1))==100
        @test length(EB.scalarization_weights(:SD))==100
        weights=EB.scalarization_weights(:FDS)
        @test length(weights)==105
        @test all(w->all(>=(0),w) && sum(w)≈1,weights)
        @test EB.scalarization_weights(:JOS1)[1]==[0.,1.]
        @test EB.scalarization_weights(:JOS1)[end]==[1.,0.]
        @test EB.run_args(["--database=test.sqlite"])["database"]=="test.sqlite"
        @test_throws ArgumentError EB.run_args(String[])
        counter=Ref(0.)
        stub=(p,x;setting,track)->make_result(converged=true,iterations=0,f_evals=0,cpu_time=0.,x=x,flag=:success)
        measured=EB.measure_solve(stub,nothing,[1.,2.];setting="fixture",cpu_clock=()->(counter[]+=.25))
        @test measured.metrics[:process_cpu_seconds]==.25
        bound=setprecision(BigFloat,256) do
            BigFloat(1)/3
        end
        @test EB.NR.exact_number(EB.exact_snapshot(bound))==Rational{BigInt}(bound)
    end
    @testset "Transactional resume preserves P2 and exact stored starts" begin
        mktempdir() do dir
            path=joinpath(dir,"results.sqlite")
            db=EB.NR.open_results(path)
            try
                EB.NR.SQLite.execute(db,"INSERT INTO instances(problem,instance_key,block,parameters_json) VALUES ('P2','old','main','{}')")
                data=Dict{String,Any}("name"=>"fixture","version"=>1)
                coords=EB.store_instance!(db,"fixture",:JOS1,data,[[1.,2.],[3.,4.]])
                @test length(coords.start_ids)==2
                original=EB.NR.query_rows(db,"SELECT * FROM starts")
                @test EB.store_instance!(db,"fixture",:JOS1,data,[[1.,2.],[3.,4.]])==coords
                @test EB.NR.query_rows(db,"SELECT * FROM starts")==original
                @test_throws ArgumentError EB.store_instance!(db,"fixture",:JOS1,data,[[1.,2.],[3.,5.]])
                @test EB.NR.query_one(db,"SELECT count(*) AS n FROM instances WHERE problem='P2'")["n"]==1
                setting=(id="explicit_n0_fixed",method=:core,control=:N0,beta_rule=:fixed)
                tid=EB.store_setting!(db,setting)
                @test EB.store_setting!(db,setting)==tid
                @test_throws ArgumentError EB.store_setting!(db,merge(setting,(method=:other,)))
                session=EB.start_session!(db;metadata=Dict("fixture"=>true))
                result=make_result(converged=false,iterations=2,f_evals=5,cpu_time=1.,x=[1.,2.],flag=:fail_time,
                    metrics=Dict{Symbol,Any}(:counters=>Dict(:model_solves=>3),:times=>Dict(:time_assess=>0.2),
                        :primary_seconds=>0.8,:inclusive_seconds=>1.,:final_crit_lower=>nothing,:final_crit_upper=>nothing))
                EB.store_run!(db,coords.instance_id,coords.start_ids[1],tid,session,result;final_f=[2.,3.])
                @test EB.completed(db,coords.instance_id,coords.start_ids[1],tid)
                @test !EB.completed(db,coords.instance_id,coords.start_ids[2],tid)
                row=EB.NR.query_one(db,"SELECT * FROM runs")
                @test row["status"]=="fail_time"
                @test row["primary_seconds"]==0.8
                @test row["final_crit_upper"]===nothing
                @test EB.NR.JSON.parse(row["final_f_json"])==[2.,3.]
                @test EB.NR.JSON.parse(row["final_x_json"])[2]==Dict("numerator"=>"2","denominator"=>"1")
                @test_throws Exception EB.store_run!(db,coords.instance_id,coords.start_ids[1],tid,session,result;final_f=[2.,3.])
                @test EB.NR.query_one(db,"SELECT count(*) AS n FROM runs")["n"]==1
                    EB.NR.SQLite.execute(db,"UPDATE instances SET problem='P2' WHERE instance_id=?",(coords.instance_id,))
                EB.end_session!(db,session)
                @test EB.NR.query_one(db,"SELECT ended_at FROM sessions")["ended_at"]!==nothing
            finally
                EB.NR.DBInterface.close!(db)
            end
        end
    end
    @testset "Additive endpoint migration retains existing compact records" begin
        mktempdir() do dir
            path=joinpath(dir,"old.sqlite")
            db=EB.NR.open_results(path)
            EB.NR.SQLite.execute(db,"INSERT INTO instances(problem,instance_key,block,parameters_json) VALUES ('P2','retained','main','{}')")
            EB.NR.SQLite.execute(db,"ALTER TABLE runs DROP COLUMN final_x_json")
            EB.NR.SQLite.execute(db,"PRAGMA user_version=1")
            EB.NR.DBInterface.close!(db)
            db=EB.NR.open_results(path)
            try
                @test EB.NR.query_one(db,"PRAGMA user_version")["user_version"]==2
                @test "final_x_json" in getindex.(EB.NR.query_rows(db,"PRAGMA table_info(runs)"),"name")
                @test EB.NR.query_one(db,"SELECT instance_key FROM instances WHERE problem='P2'")["instance_key"]=="retained"
            finally
                EB.NR.DBInterface.close!(db)
            end
        end
    end
end
