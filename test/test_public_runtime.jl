@testset "Portable public experiment entry points" begin
    include(joinpath(@__DIR__,"..","analysis","SPDSQPBenchmark.jl"))
    SQ=SPDSQPBenchmark
    @test SQ.run_args(["--database=fresh.sqlite"])["database"]=="fresh.sqlite"
    mktempdir() do dir
        path=joinpath(dir,"fresh.sqlite")
        result=SQ.run_spd(path;specs=NamedTuple[],warmup_fn=(;io)->nothing,
            metadata_fn=()->Dict("fixture"=>true),io=devnull)
        @test result["completed"]==0
        @test isfile(path)
        db=SQ.NR.open_results(path)
        try
            item=first(SQ.work_specs())
            p,starts,coords=SQ.stored_case(db,item)
            wrong=spd_instance(p.n,p.m,p.loss,p.base_id+1)
            SQ.NR.SQLite.execute(db,"UPDATE instances SET data=? WHERE instance_id=?",
                (SQ.EB.blob(SQ.EB.mapstrings(spd_data(wrong))),coords.instance_id))
            for (id,x) in zip(coords.start_ids,spd_starts(wrong))
                SQ.NR.SQLite.execute(db,"UPDATE starts SET x0=? WHERE start_id=?",
                    (SQ.EB.blob(SQ.EB.mapstrings(x)),id))
            end
            before=SQ.NR.query_rows(db,"SELECT * FROM instances")
            @test_throws ArgumentError SQ.stored_case(db,item)
            @test SQ.NR.query_rows(db,"SELECT * FROM instances")==before
        finally
            SQ.NR.DBInterface.close!(db)
        end
    end
    include(joinpath(@__DIR__,"..","analysis","Problem2Benchmark.jl"))
    P2=Problem2Benchmark
    @test P2.run_args(["--database=fresh.sqlite"])["database"]=="fresh.sqlite"
    spec=Dict("block"=>"main","d"=>2,"q"=>2,"m"=>2,"base_id"=>1,"starts"=>1)
    work=P2.panel_work([spec])
    @test length(work)==14
    @test all(t->t["phase"]=="counting" && t["initialization"]=="G0",work)
end

@testset "Problem 2 measured work, compact import and interrupted resume" begin
    P=ProxGradCMOPHM
    PB=Problem2Benchmark
    mktempdir() do root
        cp(joinpath(pkgdir(P),"Manifest.toml"),joinpath(root,"Manifest.toml"))
        spec=Dict("block"=>"main","d"=>2,"q"=>100,"m"=>2,"base_id"=>1,"starts"=>1)
        P.prepare_experiment_inputs(;root,records=[spec])
        path=joinpath(root,"numerics.sqlite")
        calls=Ref(0);warmups=Ref(0)
        function spy(problem,point;config,track)
            calls[]+=1
            calls[]==2 && throw(InterruptException())
            @test track
            @test config.maxiter==2000 && config.time_limit==120. && config.inner_time_limit==30.
            @test point!==nothing && problem.q==100
            history=[IterRecord(0,2,0.,Dict{Symbol,Any}(:status=>:accepted,:accepted=>true,
                :beta=>1.,:theta_lower=>-1.,:theta_upper=>-.5,:vnorm=>1.,:vnorm_bounds=>[.9,1.1],
                :F=>[[1.,1.],[2.,2.]])),
                IterRecord(1,2,.01,Dict{Symbol,Any}(:status=>:terminal,:F=>[[.5,.5],[1.,1.]]))]
            make_result(converged=true,iterations=1,f_evals=2,cpu_time=.01,x=point,
                flag=:success,history=history,metrics=Dict{Symbol,Any}(:model_solves=>1,:g_evals=>2,:time_assess=>0.))
        end
        warmup=(;kwargs...)->(warmups[]+=1)
        @test_throws InterruptException PB.run_problem2(path;root,solve_fn=spy,warmup_fn=warmup,io=devnull)
        @test !isfile(path)
        source=joinpath(root,"numerics-problem2-work.sqlite")
        @test isfile(source)
        summary=PB.run_problem2(path;root,solve_fn=spy,warmup_fn=warmup,io=devnull)
        @test summary["imported"]==14 && calls[]==15 && warmups[]==2
        db=PB.NR.open_results(path)
        extra=nothing
        try
            PB.NR.SQLite.execute(db,"""INSERT INTO settings(setting_key,method,control,beta_rule,initialization,parameters_json)
                VALUES ('fixture_initialization','core','N0','fixed','G1','{}')""")
            PB.NR.SQLite.execute(db,"""INSERT INTO runs(instance_id,start_id,setting_id,session_id,status,iterations,
                primary_seconds,inclusive_seconds,counters_json,times_json,caps_json)
                SELECT instance_id,start_id,(SELECT setting_id FROM settings WHERE setting_key='fixture_initialization'),
                    session_id,'success',1,.2,.3,'{}','{}','{}' FROM runs LIMIT 1""")
            extra=PB.NR.query_one(db,"SELECT * FROM runs WHERE setting_id=(SELECT setting_id FROM settings WHERE setting_key='fixture_initialization')")
        finally
            PB.NR.DBInterface.close!(db)
        end
        resumed=PB.run_problem2(path;root,solve_fn=spy,warmup_fn=warmup,io=devnull)
        @test resumed["imported"]==0 && resumed["skipped"]==14
        @test calls[]==15 && warmups[]==2
        db=PB.NR.readonly_db(path)
        try
            @test PB.NR.query_one(db,"SELECT count(*) AS n FROM runs")["n"]==15
            @test PB.NR.query_one(db,"SELECT count(*) AS n FROM traces")["n"]>0
            @test PB.NR.query_one(db,"SELECT count(*) AS n FROM runs WHERE status='success'")["n"]==15
            @test PB.NR.query_one(db,"SELECT * FROM runs WHERE run_id=?",(extra["run_id"],))==extra
        finally
            PB.NR.DBInterface.close!(db)
        end
        db=P._readonly_db(source)
        try
            @test P._experiment_store_one(db,"SELECT count(*) AS n FROM experiment_attempts WHERE state='interrupted'")["n"]==1
            @test P._experiment_store_one(db,"SELECT count(*) AS n FROM experiment_sessions WHERE ended_at IS NULL")["n"]==0
        finally
            P.DBInterface.close!(db)
        end
    end
end
