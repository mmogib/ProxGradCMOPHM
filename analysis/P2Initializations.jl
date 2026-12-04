module P2Initializations
using ProxGradCMOPHM, Dates, JSON, SHA, Printf
import ProxGradCMOPHM as PG
include("NumericsResults.jl")
const NR=NumericsResults
const RUNNER_VERSION="1.0.0"
const ROOT=normpath(joinpath(@__DIR__,".."))
const BASE_SETTINGS=("explicit_n0_fixed","explicit_n0_spectral","explicit_n3_fixed","explicit_n3_spectral")
const UTC_NOW=()->string(Dates.now(Dates.UTC))

run_args(args)=NR.results_args(args,("database",))
setting_key(task)=task["setting"]*"__"*task["initialization"]
jsonable(value)=PG._experiment_json(value)
digest(value)=PG._experiment_hash(value)

"""Use the paper's initialization work list and deterministic ordering."""
function initialization_work(manifest;expected_pairs=960,expected_runs=7680)
    records=[r for r in manifest["inputs"] if r["instance"]["block"] in ("main","cauchy")]
    work=PG.experiment_work(:initialization;records)
    length(work)==expected_runs && length(Set((t["instance_key"],t["start_id"]) for t in work))==expected_pairs ||
        throw(ArgumentError("initialization panel differs from the pinned inventory"))
    all(t->t["setting"] in BASE_SETTINGS && t["initialization"] in ("G1","G2") && t["copies"]==1,work) ||
        throw(ArgumentError("unexpected initialization task"))
    work
end

function runtime_metadata(;root=ROOT)
    PG.BLAS.set_num_threads(1)
    PG.runtime_guard()
    metadata=PG.experiment_session_metadata(;purpose="p2_initializations")
    metadata["runner_version"]=RUNNER_VERSION
    metadata["runner_sha256"]=bytes2hex(sha256(read(@__FILE__)))
    metadata
end

"""Validate the four G0 observations and shared coordinates for each input/start."""
function baseline_inputs(database,work;expected_pairs=960)
    db=NR.readonly_db(database)
    try
        pairs=Dict((t["instance_key"],t["start_id"])=>t for t in work)
        length(pairs)==expected_pairs || throw(ArgumentError("unexpected pair inventory"))
        rows=NR.query_rows(db,"""SELECT r.*,i.instance_key,i.parameters_json AS instance_parameters,
            s.source_start_id,t.setting_key,t.method,t.control,t.beta_rule,t.initialization,t.parameters_json AS setting_parameters
            FROM runs r JOIN instances i USING(instance_id) JOIN starts s USING(start_id)
            JOIN settings t USING(setting_id) WHERE i.problem='P2' AND i.block IN ('main','cauchy')
            AND t.setting_key IN ('explicit_n0_fixed','explicit_n0_spectral','explicit_n3_fixed','explicit_n3_spectral')""")
        length(rows)==4*length(pairs) || throw(ArgumentError("run Problem 2 first: G0 requires four observations per input/start"))
        coordinates=Dict{Tuple{String,Int},Tuple{Int,Int}}();slots=Set{Tuple{String,Int,String}}()
        for row in rows
            pair=(row["instance_key"],row["source_start_id"])
            haskey(pairs,pair) || throw(ArgumentError("G0 contains an unexpected input/start"))
            task=pairs[pair];base=PG._experiment_setting(row["setting_key"])
            (row["method"],row["control"],row["beta_rule"],row["initialization"])==
                (base["method"],base["control"],base["beta_rule"],"G0") || throw(ArgumentError("G0 setting semantics differ"))
            PG._experiment_enrich_spec(JSON.parse(row["instance_parameters"]))==task["instance"] ||
                throw(ArgumentError("stored input specification differs"))
            JSON.parse(row["setting_parameters"])==merge(base,Dict("initialization"=>"G0")) ||
                throw(ArgumentError("G0 setting parameters differ"))
            slot=(pair...,row["setting_key"]);slot in slots && throw(ArgumentError("duplicate G0 observation"));push!(slots,slot)
            coords=(row["instance_id"],row["start_id"])
            get(coordinates,pair,coords)==coords || throw(ArgumentError("G0 coordinates differ"));coordinates[pair]=coords
            config=PG.experiment_configuration(task)
            for (key,value) in JSON.parse(row["caps_json"])
                key in ("time_limit","inner_time_limit","maxiter","maxcalls","max_reductions","tolerance","gap_abs","gap_rel") || continue
                getproperty(config,Symbol(key))==value || throw(ArgumentError("G0 cap differs: $key"))
            end
        end
        (;coordinates,baseline_rows=length(rows))
    finally
        NR.DBInterface.close!(db)
    end
end

function validate_inputs(database;root=ROOT,environment_fn=runtime_metadata)
    environment=environment_fn(;root)
    manifest=PG.read_experiment_manifest(;root,verify=false)
    work=initialization_work(manifest)
    records=Dict(r["instance_key"]=>r for r in manifest["inputs"] if r["instance"]["block"] in ("main","cauchy"))
    for record in values(records);PG._experiment_verify_files(record;root);end
    checked=baseline_inputs(database,work)
    identity=digest(Dict("inputs_sha256"=>manifest["sha256"],"environment"=>environment))
    metadata=Dict("runtime_format"=>"public-v1","runner_version"=>RUNNER_VERSION,"identity"=>identity,
        "environment"=>environment,"pairs"=>length(checked.coordinates),"runs"=>length(work),
        "timing"=>"experiment_measure(solve_p2, copies=1); track=true; primary=outer-assessment",
        "input_loading"=>"checked archives; outside measurement")
    merge(checked,(;work,records,metadata,identity))
end

function check_resume_identity(db,identity)
    for session in NR.query_rows(db,"SELECT metadata_json FROM sessions WHERE kind='p2_initializations'")
        metadata=JSON.parse(session["metadata_json"])
        get(metadata,"runtime_format",nothing)=="public-v1" || continue
        get(metadata,"identity",nothing)==identity ||
            throw(ArgumentError("initialization resume identity changed; refusing to mix observations"))
    end
    nothing
end

function validate_retained(db,checked)
    check_resume_identity(db,checked.identity)
    expected=Dict((checked.coordinates[(t["instance_key"],t["start_id"])]...,setting_key(t))=>t for t in checked.work)
    settings=Dict(setting_key(t)=>t for t in checked.work)
    for (key,task) in settings
        row=NR.query_one(db,"SELECT * FROM settings WHERE setting_key=?",(key,))
        row===nothing && continue
        base=PG._experiment_setting(task["setting"])
        params=merge(base,Dict("base_setting"=>task["setting"],"initialization"=>task["initialization"]))
        (row["method"],row["control"],row["beta_rule"],row["initialization"])==
            (base["method"],base["control"],base["beta_rule"],task["initialization"]) && JSON.parse(row["parameters_json"])==params ||
            throw(ArgumentError("retained initialization setting differs: $key"))
    end
    setting_keys=collect(keys(settings))
    for row in NR.query_rows(db,"""SELECT r.instance_id,r.start_id,r.source_task_key,r.source_session_id,
        t.setting_key,s.kind,s.metadata_json FROM runs r JOIN settings t USING(setting_id)
        JOIN sessions s ON s.session_id=r.session_id WHERE t.setting_key IN ($(join(fill("?",length(setting_keys)),",")))""",Tuple(setting_keys))
        task=get(expected,(row["instance_id"],row["start_id"],row["setting_key"]),nothing)
        task!==nothing && row["source_task_key"]==task["key"] && row["source_session_id"]===nothing &&
            row["kind"]=="p2_initializations" && (get(JSON.parse(row["metadata_json"]),"runtime_format",nothing)!="public-v1" || get(JSON.parse(row["metadata_json"]),"identity",nothing)==checked.identity) ||
            throw(ArgumentError("retained initialization observation has different task or session provenance"))
    end
    nothing
end

function store_setting!(db,task)
    task["initialization"] in ("G1","G2") && task["setting"] in BASE_SETTINGS || throw(ArgumentError("unexpected setting"))
    base=PG._experiment_setting(task["setting"])
    params=merge(base,Dict("base_setting"=>task["setting"],"initialization"=>task["initialization"]))
    key=setting_key(task)
    row=NR.query_one(db,"SELECT * FROM settings WHERE setting_key=?",(key,))
    if row===nothing
        NR.SQLite.execute(db,"""INSERT INTO settings(setting_key,method,control,beta_rule,initialization,parameters_json)
            VALUES (?,?,?,?,?,?)""",(key,base["method"],base["control"],base["beta_rule"],task["initialization"],JSON.json(params)))
        return NR.query_one(db,"SELECT last_insert_rowid() AS id")["id"]
    end
    (row["method"],row["control"],row["beta_rule"],row["initialization"] )==
        (base["method"],base["control"],base["beta_rule"],task["initialization"]) && JSON.parse(row["parameters_json"])==params ||
        throw(ArgumentError("retained initialization setting differs: $key"))
    row["setting_id"]
end

function exact_snapshot(value)
    value isa Real && isfinite(value) || return nothing
    q=PG._exact_rational(value)
    Dict("numerator"=>string(numerator(q)),"denominator"=>string(denominator(q)))
end
point_snapshot(point)=Dict("s"=>exact_snapshot.(point.s),"z"=>exact_snapshot.(point.z))

"""Discard the tracked history/native graphs before returning to the work loop."""
function measure_terminal(task,problem,point;measure_fn=PG.experiment_measure)
    config=PG.experiment_configuration(task)
    measured=measure_fn(PG.solve_p2,problem,point,config;copies=1)
    measured.copies==1 && length(measured.results)==1 || throw(ArgumentError("initializations require one measured copy"))
    copy=only(measured.results); result=copy.result
    metrics=result===nothing ? Dict{Symbol,Any}() : result.metrics
    counters=PG._experiment_counter_summary(result)
    clocks=Dict{String,Any}(string(k)=>v for (k,v) in metrics if v isa Real &&
        (startswith(string(k),"time_") || endswith(string(k),"_seconds")))
    for key in (:outer_seconds,:primary_seconds,:inclusive_seconds,:engine_primary_seconds,:engine_inclusive_seconds,
        :process_cpu_seconds,:compile_seconds,:recompile_seconds,:gc_seconds,:allocated_bytes)
        clocks[string(key)]=getproperty(measured,key)
    end
    clocks["gc_included"]=true
    copy.error!==nothing && (clocks["error"]=copy.error)
    current=get(metrics,:final_current_interval_available,false)==true && get(metrics,:final_criticality_point_matches,false)==true &&
        result!==nothing && get(metrics,:final_criticality_iterate,nothing)==result.iterations
    source_point=get(metrics,:final_criticality_point,nothing)
    if current
        current=source_point!==nothing && get(source_point,:s,get(source_point,"s",nothing))!==nothing &&
            PG._exact_rational.(get(source_point,:s,get(source_point,"s",nothing)))==PG._exact_rational.(result.x.s) &&
            PG._exact_rational.(get(source_point,:z,get(source_point,"z",nothing)))==PG._exact_rational.(result.x.z)
    end
    lower=current ? get(metrics,:final_crit_lower,nothing) : nothing
    upper=current ? get(metrics,:final_crit_upper,nothing) : nothing
    current=current && lower!==nothing && upper!==nothing
    interval=current ? Dict("criticality_lower"=>exact_snapshot(lower),"criticality_upper"=>exact_snapshot(upper),
        "source"=>string(get(metrics,:final_criticality_source,:unavailable)),"iterate"=>result.iterations,
        "native_beta"=>exact_snapshot(get(metrics,:final_criticality_beta,nothing)),"point"=>point_snapshot(result.x)) : nothing
    last_norm=get(metrics,:vnorm_final,nothing); norm_k=get(metrics,:native_direction_iterate,nothing)
    norm_current=result!==nothing && norm_k==result.iterations && last_norm!==nothing
    final_f=nothing
    if result!==nothing && !isempty(result.history)
        terminal=last(result.history)
        terminal.k==result.iterations && (final_f=get(terminal.values,:F,nothing))
    end
    Dict{String,Any}("status"=>result===nothing ? "numerical_error" : string(result.flag),
        "iterations"=>result===nothing ? 0 : result.iterations,"model_solves"=>get(counters,"model_solves",nothing),
        "primary_seconds"=>measured.primary_seconds,"inclusive_seconds"=>measured.inclusive_seconds,
        "process_cpu_seconds"=>measured.process_cpu_seconds,"counters_json"=>JSON.json(jsonable(counters)),
        "times_json"=>JSON.json(jsonable(clocks)),"caps_json"=>JSON.json(jsonable(config.values)),
        "final_crit_lower"=>current ? NR.float_bound(lower,false) : nothing,"final_crit_upper"=>current ? NR.float_bound(upper,true) : nothing,
        "final_interval_json"=>interval===nothing ? nothing : JSON.json(interval),
        "final_crit_source"=>current ? string(get(metrics,:final_criticality_source,:unavailable)) : nothing,
        "final_crit_reason"=>current ? nothing : get(metrics,:current_interval_reason,"no current final-point certificate"),
        "final_vnorm"=>norm_current ? NR.float_bound(last_norm,true) : nothing,"final_vnorm_iterate"=>norm_current ? norm_k : nothing,
        "final_vnorm_reason"=>norm_current ? nothing : "no current native direction recorded",
        "last_native_vnorm"=>NR.float_bound(last_norm,true),"last_native_iterate"=>norm_k,
        "final_f_json"=>final_f===nothing ? nothing : JSON.json(jsonable(final_f)),
        "final_f_reason"=>final_f===nothing ? "objective values were not recorded at the final iterate" : nothing,
        "final_x_json"=>result===nothing ? nothing : JSON.json(point_snapshot(result.x)))
end

function store_terminal!(db,task,coords,tid,session,row;after_insert=(db,id)->nothing)
    fields=["instance_id","start_id","setting_id","session_id","source_task_key"]
    values=Any[coords[1],coords[2],tid,session,task["key"]]
    for key in sort!(collect(keys(row)))
        push!(fields,key); push!(values,row[key])
    end
    push!(fields,"committed_at"); push!(values,UTC_NOW())
    NR.transaction(db) do
        NR.SQLite.execute(db,"INSERT INTO runs($(join(fields,","))) VALUES ($(join(fill("?",length(values)),",")))",Tuple(values))
        id=NR.query_one(db,"SELECT last_insert_rowid() AS id")["id"]
        after_insert(db,id)
        id
    end
end

function warmup!(;root=ROOT,io=stdout,
        records=filter(s->s["block"] in ("main","cauchy"),PG.experiment_grid(;warmup=true)),
        input_fn=PG._experiment_warmup_input,backend_fn=PG._experiment_backend_warmup,measure_fn=PG.experiment_measure)
    println(io,"Unmeasured G1/G2 warm-up using shared backend fixtures and dedicated base-zero structural inputs.");flush(io)
    began=time_ns();GC.enable(true)
    Base.cumulative_compile_timing(true)
    compile_before=Base.cumulative_compile_time_ns()
    backend=try
        jsonable(backend_fn())
    catch err
        err isa InterruptException && rethrow()
        Dict{String,Any}("error"=>sprint(showerror,err,catch_backtrace()))
    finally
        Base.cumulative_compile_timing(false)
    end
    compilation=Base.cumulative_compile_time_ns().-compile_before
    backend["compile_seconds"]=Float64(compilation[1])/1e9
    backend["recompile_seconds"]=Float64(compilation[2])/1e9
    specs=PG._experiment_warmup_specs(records)
    all(s->s["block"] in ("main","cauchy"),specs) || throw(ArgumentError("unexpected initialization warm-up block"))
    observations=Dict{String,Any}[];input_seconds=0.
    for spec in specs
        input_began=time_ns()
        problem,starts=input_fn(spec;root)
        input_seconds+=(time_ns()-input_began)/1e9
        isempty(starts) && throw(ArgumentError("warm-up archive has no starts"))
        for setting in BASE_SETTINGS, initialization in ("G1","G2")
            task=PG._experiment_task(spec,setting,:initialization;start_id=1,initialization)
            config=PG.experiment_configuration(task;warmup=true)
            measured=measure_fn(PG.solve_p2,problem,first(starts),config;copies=1)
            record=PG._experiment_warmup_record(task,measured)
            record["initialization"]=initialization
            push!(observations,record)
            println(io,"Warm-up $(length(observations)): $setting/$initialization / $(spec["block"]) / d=$(spec["d"]) q=$(spec["q"]) m=$(spec["m"])")
            flush(io)
            measured=nothing
        end
        problem=nothing;starts=nothing
    end
    observed=Dict{String,Any}(key=>get(backend,key,false)===true for key in ("native_float64","bigfloat_candidate","support_lps"))
    merge!(observed,Dict("accepted_trials"=>any(r->r["updates"]>0,observations),
        "rejected_trials"=>any(r->r["rejected_evaluations"]>0,observations),
        "fallback_dispatch"=>any(r->r["fallback_calls"]>0,observations),
        "precision_escalation"=>any(r->r["precision_escalations"]>0,observations)))
    coverage=Dict("observed"=>observed,"uncovered"=>sort!([k for (k,v) in observed if !v]),
        "expected_setting_sizes"=>8*length(specs),"completed_setting_sizes"=>length(observations),"size_groups"=>length(specs),
        "state_policy"=>"fresh point/config and engine state per measured warm-up; only compact records retained")
    println(io,"G1/G2 structural warm-up complete.");flush(io)
    Dict("elapsed_seconds"=>(time_ns()-began)/1e9,"backend"=>backend,"records"=>observations,
        "coverage"=>coverage,"input_io_seconds"=>input_seconds,"warmup_caps_only"=>true,"gc_enabled"=>true)
end

function archive_loader(records;root=ROOT)
    cached_key=nothing;cached=nothing
    task->begin
        if task["instance_key"]!=cached_key
            cached=PG.experiment_input(records[task["instance_key"]];root)
            cached_key=task["instance_key"]
        end
        problem,starts=cached
        problem,starts[task["start_id"]]
    end
end

"""Append only G1/G2 compact terminal rows; any committed failure is complete."""
function run_initializations(database;root=ROOT,io=stdout,
        validate_fn=validate_inputs,loader=nothing,measure_fn=PG.experiment_measure,warmup_fn=warmup!,after_insert=(db,id)->nothing)
    checked=validate_fn(database;root)
    loader===nothing && (loader=archive_loader(checked.records;root))
    # Reject resume drift before acquiring a writer or creating a session/settings.
    readonly=NR.readonly_db(database)
    try validate_retained(readonly,checked) finally NR.DBInterface.close!(readonly) end
    db=NR.open_results(database)
    session=nothing; began=time(); completed=0;skipped=0
    try
        validate_retained(db,checked)
        tids=Dict{String,Int}()
        for task in checked.work
            key=setting_key(task)
            haskey(tids,key) || (tids[key]=store_setting!(db,task))
        end
        done=Set((r["instance_id"],r["start_id"],r["setting_id"]) for r in NR.query_rows(db,
            "SELECT instance_id,start_id,setting_id FROM runs WHERE setting_id IN ($(join(values(tids),",")))"))
        pending=count(t->(checked.coordinates[(t["instance_key"],t["start_id"])]...,tids[setting_key(t)]) ∉ done,checked.work)
        println(io,"$pending measured calls pending; $(length(checked.work)-pending) committed; $(length(checked.work)) total.");flush(io)
        pending==0 && return Dict("completed"=>0,"skipped"=>length(checked.work),"elapsed_seconds"=>time()-began)
        session="p2-initializations-"*string(time_ns())
        NR.SQLite.execute(db,"INSERT INTO sessions VALUES (?,'p2_initializations',?,?,NULL)",(session,JSON.json(checked.metadata),UTC_NOW()))
        warmup=warmup_fn(;root,io)
        metadata=merge(checked.metadata,Dict("warmup"=>warmup))
        NR.SQLite.execute(db,"UPDATE sessions SET metadata_json=? WHERE session_id=?",(JSON.json(metadata),session))
        for (ordinal,task) in enumerate(checked.work)
            coords=checked.coordinates[(task["instance_key"],task["start_id"])]; tid=tids[setting_key(task)]
            if (coords...,tid) in done
                skipped+=1;continue
            end
            problem,point=loader(task)
            row=measure_terminal(task,problem,point;measure_fn)
            store_terminal!(db,task,coords,tid,session,row;after_insert)
            push!(done,(coords...,tid));completed+=1
            @printf(io,"[%d/%d] %s start=%d %s status=%s primary_s=%.6g\n",ordinal,length(checked.work),
                task["instance"]["block"],task["start_id"],setting_key(task),row["status"],row["primary_seconds"])
            flush(io)
        end
        summary=Dict("completed"=>completed,"skipped"=>skipped,"elapsed_seconds"=>time()-began)
        println(io,JSON.json(summary));flush(io)
        summary
    finally
        try
            session!==nothing && NR.SQLite.execute(db,"UPDATE sessions SET ended_at=? WHERE session_id=?",(UTC_NOW(),session))
            NR.SQLite.execute(db,"PRAGMA wal_checkpoint(TRUNCATE)")
        finally
            NR.DBInterface.close!(db)
        end
    end
end
end
