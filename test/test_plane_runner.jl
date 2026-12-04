@testset "Hyperbolic plane compact runner is available" begin
    @test isfile(joinpath(@__DIR__,"..","analysis","PlaneBenchmark.jl"))
end
if isfile(joinpath(@__DIR__,"..","analysis","PlaneBenchmark.jl"))
    include(joinpath(@__DIR__,"..","analysis","PlaneBenchmark.jl"))
    const PB = PlaneBenchmark
    @testset "Full plane inventory and explicit resumable CLI" begin
        specs=PB.work_specs()
        @test length(PB.case_specs())==60
        @test length(specs)==4598
        @test count(w->w.diagnostic,specs)==8
        @test count(w->startswith(string(w.setting.id),"cg_"),specs)==360
        @test count(w->w.setting.method==:bento_subgradient,specs)==30
        @test all(w->w.start==1,specs[findall(w->w.diagnostic,specs)])
        @test PB.run_args(["--database=fixture.sqlite"])["database"]=="fixture.sqlite"
    end
    @testset "Plane transactions preserve old data and save complete paths" begin
        mktempdir() do dir
            path=joinpath(dir,"fixture.sqlite")
            db=PB.NR.open_results(path)
            try
                PB.ensure_paths!(db)
                PB.NR.SQLite.execute(db,"INSERT INTO instances(problem,instance_key,block,parameters_json) VALUES ('P2','retained','main','{}')")
                old=PB.NR.query_rows(db,"SELECT * FROM instances")
                p=plane_two_minimizer()
                coords=PB.store_case!(db,"two-minimizer",p)
                @test PB.store_case!(db,"two-minimizer",p)==coords
                @test PB.NR.query_rows(db,"SELECT * FROM instances WHERE problem='P2'")==old
                setting=first(filter(s->string(s.id)=="explicit_n0_fixed",plane_settings("DC")))
                tid=PB.EB.store_setting!(db,setting)
                session=PB.start_session!(db;metadata=Dict("fixture"=>true))
                result=make_result(converged=false,iterations=1,f_evals=0,cpu_time=.1,
                    x=BigFloat[.1,0],flag=:fail_time,metrics=Dict{Symbol,Any}(
                    :paths=>[BigFloat[0,0],BigFloat[.1,0]],:counters=>Dict(:model_calls=>2)))
                PB.store_observation!(db,coords.instance_id,only(coords.start_ids),tid,session,result;diagnostic=true)
                @test PB.EB.completed(db,coords.instance_id,only(coords.start_ids),tid)
                @test length(PB.NR.query_rows(db,"SELECT * FROM paths"))==2
                @test PB.NR.query_one(db,"SELECT status FROM runs")["status"]=="fail_time"
                @test_throws Exception PB.store_observation!(db,coords.instance_id,only(coords.start_ids),tid,session,result;diagnostic=true)
                @test PB.NR.query_one(db,"SELECT count(*) AS n FROM runs")["n"]==1
                @test PB.NR.query_one(db,"SELECT count(*) AS n FROM paths")["n"]==2
                malformed=make_result(converged=false,iterations=2,f_evals=0,cpu_time=.1,
                    x=[0.,0.],flag=:fail_maxit,metrics=Dict{Symbol,Any}(:paths=>[[0.,0.]]))
                badtid=PB.EB.store_setting!(db,merge(setting,(id=:fixture_other,)))
                @test_throws ArgumentError PB.store_observation!(db,coords.instance_id,only(coords.start_ids),badtid,session,malformed;diagnostic=true)
                @test !PB.EB.completed(db,coords.instance_id,only(coords.start_ids),badtid)
                PB.end_session!(db,session)
            finally
                PB.NR.DBInterface.close!(db)
            end
        end
    end
    @testset "Original final observer resolves a nearly active face" begin
        setprecision(BigFloat,768) do
            p=PlaneProblem(;pattern="DH",anchors=[zeros(2),zeros(2)],h=[0.,1.])
            x=BigFloat[sinh(BigFloat(1))-big(2.)^(-350),0]
            observed=PB.final_observation(p,x)
            @test observed.values!==nothing && all(isfinite,observed.values)
            @test observed.precision>256 && observed.reason===nothing
            limited=PB.final_observation(p,x;max_precision=256)
            @test limited.values===nothing && limited.reason!==nothing
        end
    end
    @testset "Interrupted frontend resumes exactly once without touching old runs" begin
        mktempdir() do dir
            path=joinpath(dir,"resume.sqlite")
            db=PB.NR.open_results(path)
            old=try
                PB.NR.SQLite.execute(db,"INSERT INTO sessions VALUES ('old','test','{}',NULL,NULL)")
                PB.NR.SQLite.execute(db,"INSERT INTO settings VALUES (1,'explicit_n0_fixed','core','N0','fixed','G0','{}','{}')")
                for (id,problem) in enumerate(("P2","P1"))
                    PB.NR.SQLite.execute(db,"INSERT INTO instances VALUES (?,?,?,'main','{}',NULL)",(id,problem,"old$id"))
                    PB.NR.SQLite.execute(db,"INSERT INTO starts VALUES (?,?,'1',1,NULL)",(id,id))
                    PB.NR.SQLite.execute(db,"""INSERT INTO runs(instance_id,start_id,setting_id,session_id,status,
                        counters_json,times_json,caps_json) VALUES (?,?,1,'old','success','{}','{}','{}')""",(id,id))
                end
                PB.NR.query_rows(db,"SELECT * FROM runs ORDER BY run_id")
            finally
                PB.NR.DBInterface.close!(db)
            end
            allspecs=PB.work_specs(;cases=[(;pattern="DC",loss=:squared,base_id=1)])
            specs=[allspecs[1],allspecs[2],first(filter(w->w.diagnostic,allspecs))]
            calls=Any[];interrupt=Ref(true)
            function fake(p,x;setting,track,selection,retain_path)
                push!(calls,(setting.id,copy(x),selection,retain_path))
                length(calls)==2 && interrupt[] && throw(InterruptException())
                make_result(converged=false,iterations=0,f_evals=0,cpu_time=.1,x=x,flag=:fail_time,
                    metrics=Dict{Symbol,Any}(:counters=>Dict(:model_calls=>1),
                        :paths=>retain_path ? [copy(x)] : nothing))
            end
            args=(;specs,solve_fn=fake,warmup_fn=(;io)->nothing,metadata_fn=()->Dict("fixture"=>true),io=devnull)
            @test_throws InterruptException PB.run_plane(path;args...)
            interrupt[]=false
            summary=PB.run_plane(path;args...)
            @test summary["completed"]==2 && summary["skipped"]==1
            @test length(calls)==4
            @test calls[2]==calls[3]
            @test calls[end][3:4]==(:negative,true)
            db=PB.NR.readonly_db(path)
            try
                @test PB.NR.query_rows(db,"SELECT * FROM runs WHERE run_id<=2 ORDER BY run_id")==old
                @test PB.NR.query_one(db,"SELECT count(*) AS n FROM runs WHERE run_id>2")["n"]==3
                @test PB.NR.query_one(db,"SELECT count(*) AS n FROM paths")["n"]==1
                @test PB.NR.query_one(db,"SELECT count(*) AS n FROM sessions WHERE kind='plane' AND ended_at IS NULL")["n"]==0
                @test PB.NR.query_one(db,"PRAGMA quick_check")["quick_check"]=="ok"
            finally
                PB.NR.DBInterface.close!(db)
            end
        end
    end
end
