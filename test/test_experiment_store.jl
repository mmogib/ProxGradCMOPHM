using SQLite, DBInterface, JSON

function experiment_store_fixture(key; phase="counting", group_key="", ordinal=1)
    Dict{String,Any}("key"=>key, "phase"=>phase, "instance_key"=>"tiny",
        "instance"=>Dict("block"=>"main", "d"=>1), "setting"=>"core_n0_fixed",
        "start_id"=>1, "initialization"=>0, "beta"=>1.0,
        "gap_abs"=>1e-10, "gap_rel"=>0.01, "rate_mode"=>false,
        "priority"=>1, "replicate"=>1, "copies"=>1, "group_key"=>group_key,
        "ordinal"=>ordinal)
end

@testset "Experiment session close is observed, UTC and metadata preserving" begin
    P=ProxGradCMOPHM
    mktempdir() do dir
        db=P.experiment_open_store(joinpath(dir,"sessions.db");fingerprint="sessions")
        try
            session=P.experiment_start_session!(db,Dict("power_plan"=>"fixed",
                "warmup_sha256"=>"warm","operator"=>Dict("plugged_in"=>true)))
            stamp=P.experiment_end_session!(db,session;reason="command_closed")
            @test occursin(r"^\d{4}-\d{2}-\d{2}T\d{2}:\d{2}:\d{2}\.\d{3}Z$",stamp)
            row=P._experiment_store_one(db,"SELECT * FROM experiment_sessions WHERE session_id=?",(session,))
            @test row["ended_at"]==stamp
            metadata=JSON.parse(row["metadata_json"])
            @test metadata["close_reason"]=="command_closed"
            @test metadata["power_plan"]=="fixed"
            @test metadata["warmup_sha256"]=="warm"
            @test metadata["operator"]["plugged_in"]
            @test P.experiment_end_session!(db,session;reason="second close")==stamp
            @test JSON.parse(P._experiment_store_one(db,"SELECT metadata_json FROM experiment_sessions WHERE session_id=?",(session,))["metadata_json"])==metadata
            @test_throws ArgumentError P.experiment_end_session!(db,"missing")
            @test_throws ArgumentError P.experiment_end_session!(db,session;reason=" ")
        finally
            P.experiment_close_store!(db)
        end
    end
end

@testset "Experiment recovery records detection without inventing a session end" begin
    P=ProxGradCMOPHM
    mktempdir() do dir
        db=P.experiment_open_store(joinpath(dir,"sessions.db");fingerprint="recovery-session")
        try
            old=P.experiment_start_session!(db,Dict("power_plan"=>"fixed"))
            observed=P.experiment_start_session!(db,Dict("power_plan"=>"fixed"))
            ended=P.experiment_end_session!(db,observed;reason="command_error: fixture")
            current=P.experiment_start_session!(db,Dict("power_plan"=>"fixed"))
            P.experiment_recover!(db,current)
            row=P._experiment_store_one(db,"SELECT * FROM experiment_sessions WHERE session_id=?",(old,))
            @test ismissing(row["ended_at"])
            metadata=JSON.parse(row["metadata_json"])
            @test endswith(metadata["recovery_detected_at"],"Z")
            @test !isempty(metadata["interruption_reason"])
            @test metadata["recovery_session_id"]==current
            @test metadata["power_plan"]=="fixed"
            @test !haskey(metadata,"close_reason")
            closed=P._experiment_store_one(db,"SELECT * FROM experiment_sessions WHERE session_id=?",(observed,))
            @test closed["ended_at"]==ended
            @test JSON.parse(closed["metadata_json"])["close_reason"]=="command_error: fixture"
            next=P.experiment_start_session!(db,Dict())
            P.experiment_recover!(db,next)
            @test JSON.parse(P._experiment_store_one(db,"SELECT metadata_json FROM experiment_sessions WHERE session_id=?",(old,))["metadata_json"])==metadata
        finally
            P.experiment_close_store!(db)
        end
    end
end

function experiment_store_scalar(db, sql, params=())
    q=DBInterface.execute(db,sql,params)
    try
        row=first(q)
        return row[1]
    finally
        DBInterface.close!(q)
    end
end

@testset "Experiment store locks identity and ordered work" begin
    P=ProxGradCMOPHM
    mktempdir() do dir
        path=joinpath(dir,"experiment.db")
        identity=Dict("source"=>"abc", "manifest"=>"def", "settings"=>[1,2])
        db=P.experiment_open_store(path;fingerprint=identity)
        try
            @test lowercase(experiment_store_scalar(db,"PRAGMA journal_mode"))=="wal"
            @test experiment_store_scalar(db,"PRAGMA synchronous")==2
            @test experiment_store_scalar(db,"PRAGMA foreign_keys")==1
            tasks=[experiment_store_fixture("later";ordinal=2),experiment_store_fixture("first")]
            @test P.experiment_save_work!(db,tasks)==2
            @test P.experiment_save_work!(db,reverse(tasks))==0
            @test [r["key"] for r in P.experiment_work_status(db)]==["first","later"]
            changed=deepcopy(tasks); changed[1]["copies"]=2
            @test_throws ArgumentError P.experiment_save_work!(db,changed)
            # Adding a row and then discovering drift must leave neither change.
            pushfirst!(changed,experiment_store_fixture("not-saved";ordinal=3))
            @test_throws ArgumentError P.experiment_save_work!(db,changed)
            @test length(P.experiment_work_status(db))==2
            @test_throws ArgumentError P.experiment_save_work!(db,[tasks[1]])
            @test_throws ArgumentError P.experiment_start_task!(db,"missing","missing")
            @test experiment_store_scalar(db,"SELECT count(*) FROM sqlite_master WHERE name='runs'")==0
        finally
            P.experiment_close_store!(db)
        end
        @test_throws ArgumentError P.experiment_open_store(path;fingerprint=merge(identity,Dict("source"=>"changed")))
        # Key order is immaterial to the campaign fingerprint.
        db=P.experiment_open_store(path;fingerprint=Dict(reverse(collect(identity))))
        P.experiment_close_store!(db)
    end
end

@testset "Experiment evidence has one normalized durable copy" begin
    P=ProxGradCMOPHM
    mktempdir() do dir
        db=P.experiment_open_store(joinpath(dir,"experiment.db");fingerprint=Dict("code"=>"v1"))
        try
            P.experiment_save_work!(db,[experiment_store_fixture("tiny")])
            session=P.experiment_start_session!(db,Dict("power_plan"=>"fixture"))
            attempt=P.experiment_start_task!(db,"tiny",session)
            @test attempt isa Int
            @test experiment_store_scalar(db,"SELECT state FROM experiment_attempts WHERE attempt_id=?",(attempt,))=="started"
            summary=Dict("status"=>"iteration_limit", "iterations"=>3,"elapsed"=>0.2)
            run=P.experiment_finish_task!(db,attempt,summary;
                histories=[Dict("k"=>1,"marker"=>"unique-history")],
                models=[Dict("k"=>1,"marker"=>"unique-model")],
                trials=[Dict("k"=>1,"marker"=>"unique-trial")],
                witnesses=[Dict("k"=>1,"marker"=>"unique-witness","exact"=>1//3)],
                copies=[Dict("copy_index"=>1,"status"=>"iteration_limit","elapsed"=>0.2)])
            @test run isa Int
            @test P.experiment_start_task!(db,"tiny",session)===nothing
            @test P.experiment_finish_task!(db,attempt,summary)==run
            rows=collect(P.experiment_selected_summaries(db))
            @test length(rows)==1
            @test only(rows)["status"]=="iteration_limit"
            @test only(rows)["session_id"]==session
            @test only(rows)["key"]=="tiny"
            encoded=experiment_store_scalar(db,"SELECT summary_json FROM experiment_runs")
            @test !occursin("unique-",encoded)
            @test !occursin("histories",encoded)
            for kind in (:histories,:models,:trials,:witnesses,:copies)
                children=collect(P.experiment_children(db,kind;run_id=run))
                @test length(children)==1
                @test only(children)["run_id"]==run
            end
            @test_throws ArgumentError P.experiment_children(db,:unknown)
            backup=joinpath(dir,"checkpoint.db")
            @test P.experiment_backup!(db,backup)==backup
            @test_throws ArgumentError P.experiment_backup!(db,joinpath(dir,"experiment.db"))
            @test_throws ArgumentError P.experiment_backup!(db,joinpath(dir,"experiment.db-wal"))
            copydb=P.experiment_open_store(backup;fingerprint=Dict("code"=>"v1"))
            try
                @test length(collect(P.experiment_selected_summaries(copydb)))==1
                @test length(collect(P.experiment_children(copydb,:histories)))==1
            finally
                P.experiment_close_store!(copydb)
            end
        finally
            P.experiment_close_store!(db)
        end
    end
end

@testset "Experiment crashes preserve the commit boundary" begin
    P=ProxGradCMOPHM
    stages=(:before_transaction,:after_run,:after_children,:before_commit,:during_commit,:after_commit)
    for stage in stages
        mktempdir() do dir
            path=joinpath(dir,"experiment.db")
            db=P.experiment_open_store(path;fingerprint="crash-fixture")
            P.experiment_save_work!(db,[experiment_store_fixture("tiny")])
            oldsession=P.experiment_start_session!(db,Dict("fixture"=>1))
            attempt=P.experiment_start_task!(db,"tiny",oldsession)
            hook=s -> s==stage && error("injected crash at $stage")
            @test_throws ErrorException P.experiment_finish_task!(db,attempt,
                Dict("status"=>"success");histories=[Dict("k"=>1)],crash_hook=hook)
            P.experiment_close_store!(db)
            db=P.experiment_open_store(path;fingerprint="crash-fixture")
            try
                session=P.experiment_start_session!(db,Dict("fixture"=>2))
                P.experiment_recover!(db,session)
                committed=stage==:after_commit
                @test length(collect(P.experiment_selected_summaries(db)))==Int(committed)
                @test length(collect(P.experiment_children(db,:histories)))==Int(committed)
                next=P.experiment_start_task!(db,"tiny",session)
                @test committed ? next===nothing : next isa Int
                if !committed
                    @test next!=attempt
                    @test experiment_store_scalar(db,"SELECT state FROM experiment_attempts WHERE attempt_id=?",(attempt,))=="interrupted"
                    @test !isempty(experiment_store_scalar(db,"SELECT reason FROM experiment_attempts WHERE attempt_id=?",(attempt,)))
                end
            finally
                P.experiment_close_store!(db)
            end
        end
    end
end

@testset "Experiment groups are selected atomically within one session" begin
    P=ProxGradCMOPHM
    for stage in (:before_group_complete,:after_group_complete,:after_commit)
        mktempdir() do dir
            path=joinpath(dir,"experiment.db")
            db=P.experiment_open_store(path;fingerprint="groups")
            tasks=[experiment_store_fixture("t$i";phase="timing",group_key="input",ordinal=i) for i in 1:3]
            push!(tasks,experiment_store_fixture("kept";phase="timing",group_key="complete",ordinal=4))
            P.experiment_save_work!(db,tasks)
            old=P.experiment_start_session!(db,Dict("n"=>1))
            kept=P.experiment_start_group!(db,"complete",old,["kept"])
            P.experiment_finish_task!(db,P.experiment_start_task!(db,"kept",old;group_attempt=kept),Dict("status"=>"time_limit"))
            @test length(collect(P.experiment_selected_summaries(db)))==1
            group=P.experiment_start_group!(db,"input",old,["t1","t2","t3"])
            @test_throws ArgumentError P.experiment_start_task!(db,"t1",old)
            for key in ("t1","t2")
                a=P.experiment_start_task!(db,key,old;group_attempt=group)
                P.experiment_finish_task!(db,a,Dict("status"=>"success"))
            end
            @test P.experiment_start_task!(db,"t1",old;group_attempt=group)===nothing
            @test length(collect(P.experiment_selected_summaries(db)))==1
            last=P.experiment_start_task!(db,"t3",old;group_attempt=group)
            @test_throws ErrorException P.experiment_finish_task!(db,last,Dict("status"=>"success");
                crash_hook=s -> s==stage && error("last slot crash"))
            P.experiment_close_store!(db)
            db=P.experiment_open_store(path;fingerprint="groups")
            try
                session=P.experiment_start_session!(db,Dict("n"=>2))
                P.experiment_recover!(db,session)
                @test P.experiment_start_group!(db,"complete",session,["kept"])===nothing
                if stage==:after_commit
                    @test length(collect(P.experiment_selected_summaries(db)))==4
                    @test P.experiment_start_group!(db,"input",session,["t1","t2","t3"])===nothing
                else
                    @test length(collect(P.experiment_selected_summaries(db)))==1
                    @test experiment_store_scalar(db,"SELECT state FROM experiment_group_attempts WHERE group_attempt_id=?",(group,))=="excluded"
                    @test experiment_store_scalar(db,"SELECT count(*) FROM experiment_attempts WHERE group_attempt_id=? AND state='excluded'",(group,))==3
                    redo=P.experiment_start_group!(db,"input",session,["t1","t2","t3"])
                    @test redo!=group
                    @test_throws ArgumentError P.experiment_start_task!(db,"t3",old;group_attempt=redo)
                    for key in ("t1","t2","t3")
                        a=P.experiment_start_task!(db,key,session;group_attempt=redo)
                        P.experiment_finish_task!(db,a,Dict("status"=>"success"))
                    end
                    selected=collect(P.experiment_selected_summaries(db;phase=:timing))
                    @test length(selected)==4
                    @test all(r["session_id"]==session for r in selected if r["group_key"]=="input")
                end
                @test isempty(collect(DBInterface.execute(db,"PRAGMA foreign_key_check")))
            finally
                P.experiment_close_store!(db)
            end
        end
    end
end

@testset "Experiment compact summaries refuse embedded evidence" begin
    P=ProxGradCMOPHM
    mktempdir() do dir
        db=P.experiment_open_store(joinpath(dir,"experiment.db");fingerprint="compact")
        try
            P.experiment_save_work!(db,[experiment_store_fixture("tiny")])
            session=P.experiment_start_session!(db,Dict())
            attempt=P.experiment_start_task!(db,"tiny",session)
            @test_throws ArgumentError P.experiment_finish_task!(db,attempt,
                Dict("status"=>"success","metrics"=>Dict("history"=>[Dict("k"=>1)])))
            @test_throws ArgumentError P.experiment_finish_task!(db,attempt,
                Dict("status"=>"success","metrics"=>Dict("support_calls_detail"=>
                    [Dict("kind"=>"support_event","k"=>1)])))
            @test isempty(collect(P.experiment_selected_summaries(db)))
            @test experiment_store_scalar(db,"SELECT state FROM experiment_attempts")=="started"
            # A late child validation failure rolls back the inserted run and
            # the earlier history, leaving the durable start available to recover.
            @test_throws ArgumentError P.experiment_finish_task!(db,attempt,
                Dict("status"=>"success");histories=[Dict("k"=>1)],
                copies=[Dict("history"=>[Dict("k"=>1)])])
            @test experiment_store_scalar(db,"SELECT count(*) FROM experiment_runs")==0
            @test isempty(collect(P.experiment_children(db,:histories)))
        finally
            P.experiment_close_store!(db)
        end
    end
end

@testset "Experiment external invalidation retains every completed observation" begin
    P=ProxGradCMOPHM
    mktempdir() do dir
        db=P.experiment_open_store(joinpath(dir,"experiment.db");fingerprint="external-event")
        try
            P.experiment_save_work!(db,[experiment_store_fixture("timed";phase="timing",group_key="one")])
            firstsession=P.experiment_start_session!(db,Dict("n"=>1))
            original=P.experiment_start_group!(db,"one",firstsession,["timed"])
            a=P.experiment_start_task!(db,"timed",firstsession;group_attempt=original)
            P.experiment_finish_task!(db,a,Dict("status"=>"success");histories=[Dict("k"=>1)])
            @test_throws ArgumentError P.experiment_exclude_group!(db,original,"")
            P.experiment_exclude_group!(db,original,"external clock interruption")
            @test isempty(collect(P.experiment_selected_summaries(db)))
            @test experiment_store_scalar(db,"SELECT reason FROM experiment_group_attempts")=="external clock interruption"
            @test length(collect(P.experiment_children(db,:histories)))==1
            nextsession=P.experiment_start_session!(db,Dict("n"=>2))
            P.experiment_recover!(db,nextsession)
            replacement=P.experiment_start_group!(db,"one",nextsession,["timed"])
            b=P.experiment_start_task!(db,"timed",nextsession;group_attempt=replacement)
            P.experiment_finish_task!(db,b,Dict("status"=>"success"))
            @test only(collect(P.experiment_selected_summaries(db)))["attempt_id"]==b
            @test experiment_store_scalar(db,"SELECT count(*) FROM experiment_runs")==2
            # Reaffirming the old exclusion must not clear a newer selection.
            P.experiment_exclude_group!(db,original,"external clock interruption")
            @test only(collect(P.experiment_selected_summaries(db)))["attempt_id"]==b
        finally
            P.experiment_close_store!(db)
        end
    end
end
