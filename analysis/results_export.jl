# Source projection and import; this file never calls a numerical solver.
const P2_EXPECTED=Dict("runs"=>23820,"instances"=>276,"starts"=>1740,"settings"=>14,
    "statuses"=>Dict("success"=>22698,"fail_time"=>880,"fail_maxit"=>206,
        "fail_inner_certificate"=>24,"fail_maxsolves"=>12))
const SELECTED_FROM="""FROM experiment_tasks t JOIN experiment_attempts a
    ON a.attempt_id=t.selected_attempt_id JOIN experiment_runs r ON r.attempt_id=a.attempt_id
    WHERE t.phase='counting' AND t.state='done' AND a.state='complete'"""
const _FINAL_NUMBERS=("final_crit_lower","final_crit_upper","vnorm_final",
    "final_criticality_theta_lower","final_criticality_theta_upper")

function exact_number(x)
    x===nothing && return nothing
    x isa AbstractDict && return parse(BigInt,string(x["numerator"]))//parse(BigInt,string(x["denominator"]))
    x isa Real && return isfinite(x) ? Rational{BigInt}(x) : nothing
    x isa AbstractString && return exact_number(JSON.parse(x))
    throw(ArgumentError("unsupported numeric snapshot"))
end
function float_bound(x,up)
    x=exact_number(x)
    x===nothing && return nothing
    value=Float64(x)
    isfinite(value) || return value
    wrong=up ? Rational{BigInt}(value)<x : Rational{BigInt}(value)>x
    wrong ? (up ? nextfloat(value) : prevfloat(value)) : value
end

function source_statistics(db)
    counts=query_one(db,"""SELECT count(*) AS runs,
        count(DISTINCT json_extract(t.task_json,'\$.instance_key')) AS instances,
        count(DISTINCT json_extract(t.task_json,'\$.instance_key')||':'||json_extract(t.task_json,'\$.start_id')) AS starts,
        count(DISTINCT json_extract(t.task_json,'\$.setting')) AS settings $SELECTED_FROM""")
    counts["statuses"]=Dict(row["status"]=>row["n"] for row in
        query_rows(db,"SELECT r.status,count(*) AS n $SELECTED_FROM GROUP BY r.status"))
    counts
end

function results_statistics(db)
    counts=query_one(db,"""SELECT count(*) AS runs,count(DISTINCT r.instance_id) AS instances,
        count(DISTINCT r.start_id) AS starts,count(DISTINCT setting_id) AS settings
        FROM runs r JOIN instances i USING(instance_id) WHERE i.problem='P2'""")
    counts["statuses"]=Dict(row["status"]=>row["n"] for row in query_rows(db,
        "SELECT status,count(*) AS n FROM runs JOIN instances USING(instance_id) WHERE problem='P2' GROUP BY status"))
    counts
end

# Initialization runs can share the destination database. Validate only the
# exact measured observations selected from this source, including on resume.
function imported_statistics(db,source_keys)
    rows=filter(r->(r["source_session_id"],r["source_run_id"]) in source_keys,
        query_rows(db,"""SELECT r.run_id,r.instance_id,r.start_id,r.setting_id,r.status,
            r.source_session_id,r.source_run_id,
            r.final_f_json IS NULL AS missing_final_F,
            r.final_interval_json IS NULL AS missing_final_certificate,
            (r.final_vnorm IS NULL AND r.last_native_vnorm IS NOT NULL) AS earlier_native_direction
            FROM runs r JOIN instances i USING(instance_id) WHERE i.problem='P2'"""))
    ids=Set(r["run_id"] for r in rows)
    result=Dict{String,Any}("runs"=>length(rows),
        "instances"=>length(Set(r["instance_id"] for r in rows)),
        "starts"=>length(Set(r["start_id"] for r in rows)),
        "settings"=>length(Set(r["setting_id"] for r in rows)),
        "statuses"=>Dict(status=>count(r->r["status"]==status,rows) for status in unique(r["status"] for r in rows)))
    for field in ("missing_final_F","missing_final_certificate","earlier_native_direction")
        result[field]=count(r->r[field]==1,rows)
    end
    result["traces"]=sum((r["n"] for r in query_rows(db,
        "SELECT run_id,count(*) AS n FROM traces GROUP BY run_id") if r["run_id"] in ids);init=0)
    result
end

function check_counts(actual,expected)
    expected===nothing && return
    for (name,value) in expected
        get(actual,name,nothing)==value || throw(ArgumentError("$name mismatch: expected $value, found $(get(actual,name,nothing))"))
    end
end

function rate_case(task)
    task["start_id"]==1 || return false
    task["setting"] in ("explicit_n0_fixed","explicit_n1_fixed","explicit_n3_fixed",
        "explicit_n0_spectral","explicit_n1_spectral","explicit_n3_spectral") || return false
    spec=task["instance"]
    get(spec,"block","")=="main" && return get(spec,"d",0)==2 && get(spec,"q",0)==100 && get(spec,"m",0) in (2,3)
    get(spec,"block","")=="c1" && get(spec,"variant","")=="return" && get(spec,"p",0)==1.5
end

function import_traces!(destination,source,source_id,run_id,scalars,numerics)
    # The source's stored F and Theta are at the BASE point k. Retain that indexing.
    stmt=SQLite.Stmt(source,"""SELECT sequence,json_extract(payload_json,'\$.k') AS k,
        json_extract(payload_json,'\$.beta') AS beta,
        json_extract(payload_json,'\$.theta_lower') AS theta_lower,
        json_extract(payload_json,'\$.theta_upper') AS theta_upper,
        json_extract(payload_json,'\$.vnorm_bounds') AS vnorm_bounds,
        json_extract(payload_json,'\$.vnorm') AS vnorm,
        json_extract(payload_json,'\$.F') AS F_json,
        json_extract(payload_json,'\$.status') AS status
        FROM experiment_histories WHERE run_id=? AND copy_index=1 ORDER BY sequence""";register=false)
    try
        cursor=DBInterface.execute(stmt,(source_id,))
        try
            for row in cursor
                h=_rowdict(row)
                beta=exact_number(h["beta"])
                upper_theta=exact_number(h["theta_upper"]); lower_theta=exact_number(h["theta_lower"])
                lo=upper_theta===nothing ? nothing : max(0,-upper_theta)
                hi=lower_theta===nothing ? nothing : max(0,-lower_theta)
                common_lo=lo===nothing || beta===nothing || beta<=0 ? nothing : min(1,inv(beta))*lo
                common_hi=hi===nothing || beta===nothing || beta<=0 ? nothing : max(1,inv(beta))*hi
                reference_source="native_conversion"
                if h["status"]=="terminal"
                    # Terminal audit records carry beta-one Theta with a native beta
                    # label. Use the run's certificate at its current final point.
                    lo=hi=nothing
                    current=get(scalars,"final_current_interval_available",false)==true &&
                        get(scalars,"final_criticality_point_matches",true)==true && h["k"]==get(scalars,"iterations",nothing)
                    common_lo=current ? exact_number(get(numerics,"final_crit_lower",nothing)) : nothing
                    common_hi=current ? exact_number(get(numerics,"final_crit_upper",nothing)) : nothing
                    reference_source="final_current_certificate"
                end
                normbounds=h["vnorm_bounds"]===nothing ? nothing : JSON.parse(h["vnorm_bounds"])
                # A terminal record has no native direction norm; do not manufacture one.
                normlo=normbounds===nothing ? h["vnorm"] : first(normbounds)
                normhi=normbounds===nothing ? h["vnorm"] : last(normbounds)
                SQLite.execute(destination,"INSERT INTO traces VALUES (?,?,?,?,?,?,?,?,?,?,?,?,?)",
                    (run_id,h["sequence"],h["k"],float_bound(beta,true),
                    float_bound(lo,false),float_bound(hi,true),float_bound(common_lo,false),float_bound(common_hi,true),reference_source,
                    float_bound(normlo,false),float_bound(normhi,true),h["F_json"],h["status"]))
            end
        finally
            DBInterface.close!(cursor)
        end
    finally
        DBInterface.close!(stmt)
    end
end

function ensure_coordinates!(db,task,setting)
    spec=task["instance"]; key=task["instance_key"]
    SQLite.execute(db,"INSERT OR IGNORE INTO instances(problem,instance_key,block,parameters_json) VALUES ('P2',?,?,?)",
        (key,spec["block"],JSON.json(spec)))
    iid=query_one(db,"SELECT instance_id FROM instances WHERE problem='P2' AND instance_key=?",(key,))["instance_id"]
    start=string(task["start_id"])
    SQLite.execute(db,"INSERT OR IGNORE INTO starts(instance_id,start_key,source_start_id) VALUES (?,?,?)",(iid,start,task["start_id"]))
    sid=query_one(db,"SELECT start_id FROM starts WHERE instance_id=? AND start_key=?",(iid,start))["start_id"]
    rule=get(task,"initialization","G0")
    # G0 source setting names remain readable; later G/selection/weight variants need distinct keys.
    skey=rule=="G0" ? task["setting"] : task["setting"]*":"*rule
    parameters=merge(setting,Dict("initialization"=>rule))
    SQLite.execute(db,"""INSERT OR IGNORE INTO settings(setting_key,method,control,beta_rule,initialization,parameters_json)
        VALUES (?,?,?,?,?,?)""",(skey,get(setting,"method",task["setting"]),get(setting,"control",nothing),
            get(setting,"beta_rule",nothing),rule,JSON.json(parameters)))
    config=query_one(db,"SELECT setting_id,parameters_json FROM settings WHERE setting_key=?",(skey,))
    JSON.parse(config["parameters_json"])==parameters || throw(ArgumentError("setting key is already used with different parameters: $skey"))
    (iid,sid,config["setting_id"])
end

function import_run!(db,source,record,task,scalars,numerics,setting,import_session)
    iid,sid,setting_id=ensure_coordinates!(db,task,setting)
    counters=Dict{String,Any}(k=>v for (k,v) in scalars if occursin(r"eval|solve|calls|requests|hits|retr|refinement|iteration|iters|fallback|continuation|skips|accepts|reuse|precision|unsuccessful|rejected_models|allocated_bytes|errors|attempts",k))
    if get(setting,"method",nothing)=="core"
        # The old core summary filled an uninstrumented accepted-f counter with 0.
        # Recover actual work from already recorded accepted trials, retaining the raw scalar.
        counters["source_f_evals_accepted"]=get(scalars,"f_evals_accepted",nothing)
        totals=query_one(source,"""SELECT count(*) AS n,count(json_extract(payload_json,'\$.f_evals')) AS available,
            sum(json_extract(payload_json,'\$.f_evals')) AS total FROM experiment_trials
            WHERE run_id=? AND copy_index=1 AND json_extract(payload_json,'\$.status')='accepted'""",(record["source_run_id"],))
        counters["f_evals_accepted"]=totals["n"]==totals["available"] ? something(totals["total"],0) : nothing
    end
    capnames=("time_limit","inner_time_limit","maxiter","maxcalls","max_reductions","tolerance","gap_abs","gap_rel","wall_cap_disabled")
    caps=Dict(k=>scalars[k] for k in capnames if haskey(scalars,k))
    clocks=Dict(k=>v for (k,v) in scalars if (startswith(k,"time_") || endswith(k,"_seconds")) && !(k in capnames))
    current=get(scalars,"final_current_interval_available",false)==true && get(scalars,"final_criticality_point_matches",true)==true
    lower=current ? get(numerics,"final_crit_lower",nothing) : nothing
    upper=current ? get(numerics,"final_crit_upper",nothing) : nothing
    interval=if lower===nothing || upper===nothing
        nothing
    else
        provenance=Dict{String,Any}(k=>v for (k,v) in scalars if startswith(k,"final_criticality_") && k!="final_criticality_point")
        provenance["criticality_lower"]=lower;provenance["criticality_upper"]=upper
        provenance["source_theta_lower"]=get(numerics,"final_criticality_theta_lower",nothing)
        provenance["source_theta_upper"]=get(numerics,"final_criticality_theta_upper",nothing)
        JSON.json(provenance)
    end
    last=query_one(source,"""SELECT json_extract(payload_json,'\$.k') AS k,
        json_extract(payload_json,'\$.F') AS F_json FROM experiment_histories
        WHERE run_id=? AND copy_index=1 ORDER BY sequence DESC LIMIT 1""",(record["source_run_id"],))
    final_F=last!==nothing && last["k"]==get(scalars,"iterations",nothing) ? last["F_json"] : nothing
    f_reason=final_F===nothing ? "objective values were not recorded at the final iterate" : nothing
    norm_k=get(scalars,"native_direction_iterate",nothing)
    norm_reason=norm_k==get(scalars,"iterations",nothing) ? nothing : "last native direction is from an earlier iterate"
    last_norm=float_bound(get(numerics,"vnorm_final",nothing),true)
    final_norm=norm_reason===nothing ? last_norm : nothing
    values=(iid,sid,setting_id,record["source_run_id"],record["task_key"],record["source_session_id"],import_session,
        record["status"],get(scalars,"iterations",nothing),get(scalars,"model_solves",nothing),
        get(scalars,"primary_seconds",nothing),get(scalars,"inclusive_seconds",nothing),get(scalars,"process_cpu_seconds",nothing),
        JSON.json(counters),JSON.json(clocks),JSON.json(caps),float_bound(lower,false),float_bound(upper,true),interval,
        get(scalars,"final_criticality_source",nothing),current ? nothing : "no current final-point certificate",
        final_norm,norm_reason===nothing ? norm_k : nothing,norm_reason,last_norm,norm_k,final_F,f_reason,record["committed_at"])
    SQLite.execute(db,"""INSERT INTO runs(instance_id,start_id,setting_id,source_run_id,source_task_key,source_session_id,session_id,
        status,iterations,model_solves,primary_seconds,inclusive_seconds,process_cpu_seconds,counters_json,times_json,caps_json,
        final_crit_lower,final_crit_upper,final_interval_json,final_crit_source,final_crit_reason,final_vnorm,
        final_vnorm_iterate,final_vnorm_reason,last_native_vnorm,last_native_iterate,final_f_json,final_f_reason,committed_at)
        VALUES ($(join(fill("?",length(values)),",")))""",values)
    run_id=query_one(db,"SELECT last_insert_rowid() AS id")["id"]
    rate_case(task) && import_traces!(db,source,record["source_run_id"],run_id,scalars,numerics)
end

"""Stream selected counting observations; resume retained successes and failures alike."""
function export_p2(source_path,destination_path;expected=P2_EXPECTED,io=stdout)
    source_name=realpath(source_path)
    destination_name=ispath(destination_path) ? realpath(destination_path) : abspath(destination_path)
    (Sys.iswindows() ? lowercase(source_name)==lowercase(destination_name) : source_name==destination_name) &&
        throw(ArgumentError("source and destination must differ"))
    started=time()
    source=readonly_db(source_path)
    destination=nothing
    imported=0; skipped=0
    try
        source_counts=source_statistics(source)
        check_counts(source_counts,expected)
        identity=query_one(source,"SELECT fingerprint_json FROM experiment_identity")
        fingerprint=identity===nothing ? Dict() : JSON.parse(identity["fingerprint_json"])
        settings=Dict(s["id"]=>s for s in get(fingerprint,"settings",[]))
        destination=open_results(destination_path)
        for session in query_rows(source,"SELECT * FROM experiment_sessions")
            SQLite.execute(destination,"INSERT OR IGNORE INTO sessions VALUES (?,?,?,?,?)",
                (session["session_id"],"source",JSON.json(Dict("environment"=>JSON.parse(session["metadata_json"]),"numerical_provenance"=>fingerprint)),
                    session["started_at"],session["ended_at"]))
        end
        import_session="import-"*string(time_ns())
        root=dirname(@__DIR__)
        commit=try readchomp(pipeline(`git -c safe.directory=$root -C $root rev-parse HEAD`;stderr=devnull)) catch; nothing end
        metadata=Dict{String,Any}("julia"=>string(VERSION),"sqlite"=>string(Base.pkgversion(SQLite)),
            "json"=>string(Base.pkgversion(JSON)),"commit"=>commit,"source"=>abspath(source_path),
            "accepted_f_counter"=>"Algorithm 1 values aggregated from recorded accepted trials; source summary retained separately",
            "source_default_max_reductions"=>60)
        SQLite.execute(destination,"INSERT INTO sessions VALUES (?,?,?,? ,NULL)",
            (import_session,"import",JSON.json(metadata),string(now(UTC))))
        retained=Set((r["source_session_id"],r["source_run_id"]) for r in query_rows(destination,
            "SELECT source_session_id,source_run_id FROM runs WHERE source_session_id IS NOT NULL"))
        snapshots=join(["'$key',json_extract(r.summary_json,'\$.$key')" for key in _FINAL_NUMBERS],",")
        sql="""SELECT t.task_key,t.task_json,r.run_id AS source_run_id,a.session_id AS source_session_id,r.status,r.committed_at,
            (SELECT json_group_object(j.key,j.value) FROM json_each(r.summary_json) j
             WHERE j.type IN ('integer','real','text','true','false','null')) AS scalar_json,
            json_object($snapshots) AS number_json $SELECTED_FROM ORDER BY t.ordinal"""
        selected_keys=Set{Tuple{Any,Any}}()
        stmt=SQLite.Stmt(source,sql;register=false)
        try
            cursor=DBInterface.execute(stmt)
            try
                for entry in cursor
                    row=_rowdict(entry)
                    key=(row["source_session_id"],row["source_run_id"])
                    push!(selected_keys,key)
                    if key in retained
                        skipped+=1
                        continue
                    end
                    task=JSON.parse(row["task_json"])
                    transaction(destination) do
                        import_run!(destination,source,row,task,JSON.parse(row["scalar_json"]),JSON.parse(row["number_json"]),get(settings,task["setting"],Dict()),import_session)
                    end
                    imported+=1
                    if imported%250==0
                        println(io,"Imported $imported; skipped $skipped; $(round(time()-started;digits=1)) seconds")
                        flush(io)
                    end
                end
            finally
                DBInterface.close!(cursor)
            end
        finally
            DBInterface.close!(stmt)
        end
        result=imported_statistics(destination,selected_keys)
        check_counts(result,source_counts)
        integrity=query_one(destination,"PRAGMA quick_check")["quick_check"]
        integrity=="ok" || error("results database check failed: $integrity")
        isempty(query_rows(destination,"PRAGMA foreign_key_check")) || error("results foreign-key check failed")
        result["checks"]=Dict("source_counts"=>true,"expected_counts"=>expected!==nothing,"quick_check"=>integrity,"foreign_keys"=>true)
        result["imported"]=imported;result["skipped"]=skipped
        result["seconds"]=time()-started
        metadata["result"]=result
        SQLite.execute(destination,"UPDATE sessions SET ended_at=?,metadata_json=? WHERE session_id=?",
            (string(now(UTC)),JSON.json(metadata),import_session))
        query_rows(destination,"PRAGMA wal_checkpoint(TRUNCATE)")
        result["seconds"]=time()-started
        result["bytes"]=filesize(destination_path)
        println(io,JSON.json(result))
        result
    finally
        destination===nothing || DBInterface.close!(destination)
        DBInterface.close!(source)
    end
end
