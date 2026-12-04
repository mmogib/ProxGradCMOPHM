using Test, ProxGradCMOPHM

@testset "P2 initialization compact frontend exists" begin
    @test isfile(joinpath(@__DIR__,"..","analysis","P2Initializations.jl"))
end
if isfile(joinpath(@__DIR__,"..","analysis","P2Initializations.jl"))
    include(joinpath(@__DIR__,"..","analysis","P2Initializations.jl"))
    const PI=P2Initializations
    const PIR=PI.NR
    @testset "Original initialization inventory and configurations" begin
        manifest=ProxGradCMOPHM.read_experiment_manifest(;verify=false)
        work=PI.initialization_work(manifest)
        @test length(work)==7680
        @test length(Set((t["instance_key"],t["start_id"]) for t in work))==960
        @test Set(t["initialization"] for t in work)==Set(["G1","G2"])
        @test all(t->t["instance"]["block"] in ("main","cauchy"),work)
        @test PI.run_args(["--database=a.sqlite"])["database"]=="a.sqlite"
        @test_throws ArgumentError PI.run_args(["--database=a.sqlite","--force"])
        for initialization in ("G1","G2")
            task=first(filter(t->t["initialization"]==initialization,work))
            config=ProxGradCMOPHM.experiment_configuration(task)
            @test config.initialization==Symbol(initialization)
            @test (config.fixed_alpha,config.expansion,config.alpha_min)==(.5,1.,1e-4)
            @test config.maxiter==2000 && config.maxcalls==10000
            @test config.time_limit==120. && config.inner_time_limit==30.
            @test PI.setting_key(task)==task["setting"]*"__"*initialization
        end
    end

    function pi_measured(result;error=nothing)
        (;copies=1,results=[(;result,error,copy_index=1,outer_seconds=1.,process_cpu_seconds=.7,compile_seconds=0.,recompile_seconds=0.)],
            primary_seconds=.8,inclusive_seconds=1.,outer_seconds=1.,outer_total_seconds=1.,process_cpu_seconds=.7,
            compile_seconds=0.,recompile_seconds=0.,gc_seconds=0.,allocated_bytes=0,engine_primary_seconds=.6,engine_inclusive_seconds=.8)
    end

    @testset "Original fresh-state timer boundary and current certificate evidence" begin
        spec=Dict("block"=>"main","d"=>1,"q"=>1,"m"=>1,"base_id"=>1,"starts"=>1)
        task=first(ProxGradCMOPHM.experiment_work(:initialization;records=[spec]))
        point=ProductPoint([0.],[.2]); saw_track=Ref(false)
        stub=(p,x;config,track)->begin
            saw_track[]=track
            @test x!==point && x.s!==point.s
            x.s[1]=.1
            make_result(converged=true,iterations=1,f_evals=7,cpu_time=.01,x=x,flag=:success,
                metrics=Dict(:g_evals=>384,:g_requests=>1455,:time_assess=>.2))
        end
        tick=Ref(UInt64(0))
        original=(solve,p,x,config;copies)->begin
            @test solve===ProxGradCMOPHM.solve_p2 && copies==1
            ProxGradCMOPHM.experiment_measure(stub,p,x,config;copies,clock=()->(tick[]+=1_000_000_000),cpu_clock=()->0.,compile_clock=()->(0,0))
        end
        row=PI.measure_terminal(task,nothing,point;measure_fn=original)
        @test saw_track[] && point.s==[0.]
        @test row["inclusive_seconds"]==3. && row["primary_seconds"]==2.8
        counters=PI.JSON.parse(row["counters_json"])
        @test counters["g_evals"]==384 && counters["g_requests"]==1455
        @test row["final_crit_reason"]!==nothing
        bound=setprecision(BigFloat,256) do
            BigFloat(1)/3
        end
        metrics=Dict{Symbol,Any}(:g_evals=>3,:final_current_interval_available=>true,:final_criticality_point_matches=>true,
            :final_criticality_iterate=>1,:final_criticality_point=>Dict(:s=>point.s,:z=>point.z),
            :final_crit_lower=>bound,:final_crit_upper=>2bound,:final_criticality_beta=>1.,
            :final_criticality_source=>:reference_beta_one,:vnorm_final=>bound,:native_direction_iterate=>1)
        result=make_result(converged=true,iterations=1,f_evals=2,cpu_time=.1,x=point,flag=:success,metrics=metrics,
            history=[IterRecord(1,2,.1,Dict{Symbol,Any}(:F=>[1.5]))])
        measure=(args...;kwargs...)->pi_measured(result)
        row=PI.measure_terminal(task,nothing,point;measure_fn=measure)
        interval=PI.JSON.parse(row["final_interval_json"])
        @test PIR.exact_number(interval["criticality_lower"])==Rational{BigInt}(bound)
        @test row["final_vnorm_iterate"]==1 && row["final_f_json"]=="[1.5]"
        @test PI.JSON.parse(row["counters_json"])==ProxGradCMOPHM._experiment_counter_summary(result)
        result.metrics[:final_criticality_point]=Dict(:s=>[.01],:z=>point.z)
        result.metrics[:native_direction_iterate]=0
        stale=PI.measure_terminal(task,nothing,point;measure_fn=measure)
        @test stale["final_interval_json"]===nothing && stale["final_crit_upper"]===nothing
        @test stale["final_vnorm"]===nothing && stale["last_native_iterate"]==0
        failed=PI.measure_terminal(task,nothing,point;measure_fn=(args...;kwargs...)->pi_measured(nothing;error="native error"))
        @test failed["status"]=="numerical_error" && failed["final_x_json"]===nothing
        @test PI.JSON.parse(failed["times_json"])["error"]=="native error"
    end

    @testset "G1/G2 warm-up retains original backend and structural coverage" begin
        seen=Any[]; inputs=Any[]; backends=Ref(0)
        records=filter(s->s["block"] in ("main","cauchy"),ProxGradCMOPHM.experiment_grid(;warmup=true))
        specs=ProxGradCMOPHM._experiment_warmup_specs(records)
        input=(spec;root)->begin
            @test spec["base_id"]==0
            push!(inputs,spec)
            spec,[ProductPoint([0.],[.2])]
        end
        backend=()->begin
            backends[]+=1
            Dict("native_float64"=>true,"bigfloat_candidate"=>true,"support_lps"=>true)
        end
        measure=(solve,problem,point,config;copies)->begin
            @test solve===ProxGradCMOPHM.solve_p2 && copies==1
            @test config.maxiter==2 && config.time_limit==5. && config.inner_time_limit==5.
            @test config.initialization in (:G1,:G2) && config.control in (:N0,:N3)
            push!(seen,(problem["block"],problem["d"],problem["q"],problem["m"],config.control,config.beta_rule,config.initialization))
            pi_measured(nothing)
        end
        warm=PI.warmup!(;io=IOBuffer(),records,input_fn=input,backend_fn=backend,measure_fn=measure)
        @test backends[]==1 && inputs==specs
        @test length(Set(seen))==8*length(specs)
        @test Set(last.(seen))==Set((:G1,:G2))
        @test warm["coverage"]["completed_setting_sizes"]==8*length(specs)
        @test warm["coverage"]["size_groups"]==length(specs)
        @test all(r->r["initialization"] in ("G1","G2"),warm["records"])
    end

    function pi_fixture(dir)
        path=joinpath(dir,"fixture.sqlite")
        db=PIR.open_results(path)
        record=Dict("block"=>"main","d"=>1,"q"=>1,"m"=>1,"base_id"=>1,"starts"=>1)
        manifest=Dict("inputs"=>[Dict("instance"=>ProxGradCMOPHM._experiment_enrich_spec(record))])
        work=PI.initialization_work(manifest;expected_pairs=1,expected_runs=8)
        key=first(work)["instance_key"]
        PIR.SQLite.execute(db,"INSERT INTO instances VALUES (1,'P2',?,'main',?,NULL)",(key,PI.JSON.json(first(work)["instance"])))
        PIR.SQLite.execute(db,"INSERT INTO starts VALUES (5,1,'retained-key',1,NULL)")
        profile=Dict("reference_revision"=>"reference","inputs_sha256"=>"input","expected_pairs"=>1,"expected_runs"=>8)
        environment=Dict("commit"=>"reference","julia"=>string(VERSION),"julia_threads"=>1,"blas_threads"=>1,
            "cpu"=>Sys.CPU_NAME,"kernel"=>string(Sys.KERNEL),"package_versions"=>Dict("JSON"=>"0.21.4"),"power_plan"=>"power")
        metadata=Dict("environment"=>environment,"numerical_provenance"=>Dict("inputs_sha256"=>"input"))
        PIR.SQLite.execute(db,"INSERT INTO sessions VALUES ('old','source',?,'before','after')",(PI.JSON.json(metadata),))
        for (j,setting) in enumerate(filter(s->s["control"] in ("N0","N3") && s["method"]=="core",ProxGradCMOPHM.experiment_settings()))
            params=merge(setting,Dict("initialization"=>"G0"))
            PIR.SQLite.execute(db,"INSERT INTO settings(setting_id,setting_key,method,control,beta_rule,initialization,parameters_json) VALUES (?,?,?,?,?,'G0',?)",
                (j,setting["id"],setting["method"],setting["control"],setting["beta_rule"],PI.JSON.json(params)))
            PIR.SQLite.execute(db,"INSERT INTO runs(instance_id,start_id,setting_id,source_session_id,session_id,status,iterations,primary_seconds,inclusive_seconds,counters_json,times_json,caps_json) VALUES (1,5,?,'old','old','success',2,1.,1.2,'{}','{}','{}')",(j,))
        end
        PIR.DBInterface.close!(db)
        (;path,work,profile,environment)
    end

    @testset "Read-only baseline validation and protected original coordinates" begin
        mktempdir() do dir
            f=pi_fixture(dir); before=read(f.path)
            checked=PI.baseline_inputs(f.path,f.work;expected_pairs=1)
            @test length(checked.coordinates)==1
            @test only(values(checked.coordinates))==(1,5)
            @test read(f.path)==before
            @test read(f.path)==before
            db=PIR.open_results(f.path)
            try
                task=first(f.work)
                tid=PI.store_setting!(db,task)
                @test PI.store_setting!(db,task)==tid
                row=PIR.query_one(db,"SELECT * FROM settings WHERE setting_id=?",(tid,))
                params=PI.JSON.parse(row["parameters_json"])
                @test row["initialization"]==task["initialization"]
                @test params["base_setting"]==task["setting"]
                @test params["initialization"]==task["initialization"]
                PIR.SQLite.execute(db,"UPDATE settings SET parameters_json='{}' WHERE setting_id=?",(tid,))
                @test_throws ArgumentError PI.store_setting!(db,task)
            finally
                PIR.DBInterface.close!(db)
            end
        end
    end

    @testset "Atomic compact results, exact original g evaluations and resume" begin
        mktempdir() do dir
            f=pi_fixture(dir)
            checked=PI.baseline_inputs(f.path,f.work;expected_pairs=1)
            point=ProxGradCMOPHM.ProductPoint([0.],[.2])
            calls=Ref(0); warmups=Ref(0)
            loader=task->(nothing,point)
            measure=(solve,p,x,c;copies)->begin
                @test solve===ProxGradCMOPHM.solve_p2 && copies==1
                @test x===point && c.initialization in (:G1,:G2)
                calls[]+=1
                calls[]==3 && throw(InterruptException())
                result=make_result(converged=false,iterations=2,f_evals=7,cpu_time=.6,x=deepcopy(x),flag=:fail_time,
                    history=[ProxGradCMOPHM.IterRecord(2,7,.6)],metrics=Dict(:g_evals=>384,:g_requests=>1455,:model_solves=>3,:time_assess=>.2))
                (;copies=1,results=[(;result,error=nothing,copy_index=1,outer_seconds=1.,process_cpu_seconds=.7,compile_seconds=0.,recompile_seconds=0.)],
                    primary_seconds=.8,inclusive_seconds=1.,outer_seconds=1.,outer_total_seconds=1.,process_cpu_seconds=.7,
                    compile_seconds=0.,recompile_seconds=0.,gc_seconds=0.,allocated_bytes=0,engine_primary_seconds=.6,engine_inclusive_seconds=.8)
            end
            checked_fixture=(database;kwargs...)->merge(checked,(;work=f.work,metadata=Dict("runtime_format"=>"public-v1","identity"=>"same"),identity="same"))
            warmup=(;io,kwargs...)->(warmups[]+=1)
            db=PIR.readonly_db(f.path)
            original=try Dict(t=>PIR.query_rows(db,"SELECT * FROM $t") for t in ("instances","starts","settings","sessions","runs")) finally PIR.DBInterface.close!(db) end
            @test_throws InterruptException PI.run_initializations(f.path;validate_fn=checked_fixture,loader,measure_fn=measure,warmup_fn=warmup,io=IOBuffer())
            db=PIR.readonly_db(f.path)
            try
                rows=PIR.query_rows(db,"SELECT * FROM runs WHERE source_session_id IS NULL")
                @test length(rows)==2
                @test all(r->r["status"]=="fail_time" && r["primary_seconds"]==.8 && r["inclusive_seconds"]==1.,rows)
                @test all(r->PI.JSON.parse(r["counters_json"])["g_evals"]==384,rows)
                @test all(r->r["final_crit_upper"]===nothing && r["final_f_json"]===nothing,rows)
                @test PIR.query_one(db,"SELECT count(*) AS n FROM traces")["n"]==0
                @test all(r->r["ended_at"]!==nothing,PIR.query_rows(db,"SELECT * FROM sessions"))
            finally
                PIR.DBInterface.close!(db)
            end
            calls[]=3
            summary=PI.run_initializations(f.path;validate_fn=checked_fixture,loader,measure_fn=measure,warmup_fn=warmup,io=IOBuffer())
            @test summary["completed"]==6 && summary["skipped"]==2
            summary=PI.run_initializations(f.path;validate_fn=checked_fixture,loader,measure_fn=measure,warmup_fn=warmup,io=IOBuffer())
            @test summary["completed"]==0 && summary["skipped"]==8
            @test warmups[]==2
            db=PIR.readonly_db(f.path)
            try
                for table in keys(original)
                    retained=PIR.query_rows(db,"SELECT * FROM $table")
                    @test all(row->row in retained,original[table])
                end
            finally
                PIR.DBInterface.close!(db)
            end
            drift=(database;kwargs...)->merge(checked,(;work=f.work,metadata=Dict("runtime_format"=>"public-v1","identity"=>"other"),identity="other"))
            @test_throws ArgumentError PI.run_initializations(f.path;validate_fn=drift,loader,measure_fn=measure,warmup_fn=warmup,io=IOBuffer())
            db=PIR.open_results(f.path)
            try
                PIR.SQLite.execute(db,"UPDATE runs SET source_task_key='changed' WHERE run_id=(SELECT max(run_id) FROM runs)")
            finally
                PIR.DBInterface.close!(db)
            end
            @test_throws ArgumentError PI.run_initializations(f.path;validate_fn=checked_fixture,loader,measure_fn=measure,warmup_fn=warmup,io=IOBuffer())
        end
    end

    @testset "A failed compact transaction leaves its solve resumable" begin
        mktempdir() do dir
            f=pi_fixture(dir); checked=PI.baseline_inputs(f.path,f.work;expected_pairs=1)
            checked_fixture=(database;kwargs...)->merge(checked,(;work=f.work,metadata=Dict("runtime_format"=>"public-v1","identity"=>"same"),identity="same"))
            point=ProductPoint([0.],[.2]); calls=Ref(0)
            measure=(args...;kwargs...)->begin
                calls[]+=1
                pi_measured(nothing;error="retained engine error")
            end
            loader=task->(nothing,point);warmup=(;io,kwargs...)->nothing
            @test_throws ErrorException PI.run_initializations(f.path;validate_fn=checked_fixture,loader,measure_fn=measure,warmup_fn=warmup,
                after_insert=(db,id)->error("injected write interruption"),io=IOBuffer())
            db=PIR.readonly_db(f.path)
            try
                @test PIR.query_one(db,"SELECT count(*) AS n FROM runs")["n"]==4
                @test all(r->r["ended_at"]!==nothing,PIR.query_rows(db,"SELECT * FROM sessions"))
            finally
                PIR.DBInterface.close!(db)
            end
            summary=PI.run_initializations(f.path;validate_fn=checked_fixture,loader,measure_fn=measure,warmup_fn=warmup,io=IOBuffer())
            @test summary["completed"]==8 && calls[]==9
        end
    end
    if haskey(ENV,"PROXGRAD_INITIALIZATION_DATABASE")
        @testset "Stored initialization input validation is read-only" begin
            database=ENV["PROXGRAD_INITIALIZATION_DATABASE"]
            before=ProxGradCMOPHM._experiment_file_hash(database)
            # Read-only validation runs no solver and may coexist with the user's idle REPL.
            # The numerical launcher retains the single-thread runtime policy.
            checked=PI.validate_inputs(database)
            @test length(checked.work)==7680
            @test length(checked.coordinates)==960
            @test checked.baseline_rows==3840
            @test ProxGradCMOPHM._experiment_file_hash(database)==before
        end
    end
end
