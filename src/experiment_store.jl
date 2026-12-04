# Durable experiment work, retained attempts and normalized evidence.

const EXPERIMENT_STORE_VERSION = 1
const _EXPERIMENT_CHILD_TABLES = Dict(
    :histories=>"experiment_histories", :models=>"experiment_models",
    :trials=>"experiment_trials", :witnesses=>"experiment_witnesses",
    :copies=>"experiment_copies")
const _EXPERIMENT_EVIDENCE_FIELDS = Set(("history","histories","models",
    "model_events","model_calls","trials","trial_events","trial_records",
    "model_calls_detail","model_problems_detail","support_calls_detail","assessment_skip_records",
    "tr_ratio_records","witnesses","copies","copy_summaries"))

# A callback must return normally to SQLite. Retain an injected exception and
# return a nonzero vote so SQLite itself aborts its COMMIT, then rethrow in Julia.
mutable struct _ExperimentCommitInjection
    hook::Any
    exception::Any
end

function _experiment_commit_vote(pointer::Ptr{Cvoid})::Cint
    injection=unsafe_pointer_to_objref(pointer)::_ExperimentCommitInjection
    try
        injection.hook(:during_commit)
        return Cint(0)
    catch exception
        injection.exception=exception
        return Cint(1)
    end
end

function _experiment_store_commit!(db,hook)
    if hook===nothing
        SQLite.execute(db,"COMMIT")
        return nothing
    end
    injection=_ExperimentCommitInjection(hook,nothing)
    callback=@cfunction(_experiment_commit_vote,Cint,(Ptr{Cvoid},))
    GC.@preserve injection begin
        SQLite.C.sqlite3_commit_hook(db.handle,callback,pointer_from_objref(injection))
        try
            SQLite.execute(db,"COMMIT")
        catch
            injection.exception===nothing || throw(injection.exception)
            rethrow()
        finally
            SQLite.C.sqlite3_commit_hook(db.handle,C_NULL,C_NULL)
        end
    end
    return nothing
end

function _experiment_store_one(db, sql, params=())
    cursor=DBInterface.execute(db,sql,params)
    try
        entry=iterate(cursor)
        entry===nothing && return nothing
        row=first(entry)
        return Dict{String,Any}(string(k)=>row[k] for k in cursor.names)
    finally
        DBInterface.close!(cursor)
    end
end

function _experiment_store_rows(db, sql, params=())
    cursor=DBInterface.execute(db,sql,params)
    try
        return [Dict{String,Any}(string(k)=>row[k] for k in cursor.names) for row in cursor]
    finally
        DBInterface.close!(cursor)
    end
end

function _experiment_store_transaction(f, db;commit_hook=nothing)
    SQLite.intransaction(db) && throw(ArgumentError("experiment operations require an autocommit connection"))
    SQLite.execute(db,"BEGIN IMMEDIATE")
    try
        result=f()
        _experiment_store_commit!(db,commit_hook)
        return result
    catch
        SQLite.intransaction(db) && SQLite.execute(db,"ROLLBACK")
        rethrow()
    end
end

function _experiment_store_schema!(db)
    statements=[
        """CREATE TABLE IF NOT EXISTS experiment_identity (
            singleton INTEGER PRIMARY KEY CHECK(singleton=1),
            schema_version INTEGER NOT NULL, fingerprint_hash TEXT NOT NULL,
            fingerprint_json TEXT NOT NULL, created_at TEXT NOT NULL)""",
        """CREATE TABLE IF NOT EXISTS experiment_sessions (
            session_id TEXT PRIMARY KEY, metadata_json TEXT NOT NULL,
            started_at TEXT NOT NULL, ended_at TEXT)""",
        """CREATE TABLE IF NOT EXISTS experiment_groups (
            group_key TEXT PRIMARY KEY,
            selected_group_attempt_id INTEGER REFERENCES experiment_group_attempts(group_attempt_id))""",
        """CREATE TABLE IF NOT EXISTS experiment_tasks (
            task_key TEXT PRIMARY KEY, phase TEXT NOT NULL, ordinal INTEGER NOT NULL CHECK(ordinal>0),
            group_key TEXT NOT NULL, task_json TEXT NOT NULL,
            state TEXT NOT NULL DEFAULT 'pending' CHECK(state IN ('pending','started','done')),
            selected_attempt_id INTEGER REFERENCES experiment_attempts(attempt_id),
            UNIQUE(phase,ordinal))""",
        """CREATE TABLE IF NOT EXISTS experiment_group_attempts (
            group_attempt_id INTEGER PRIMARY KEY,
            group_key TEXT NOT NULL REFERENCES experiment_groups(group_key),
            session_id TEXT NOT NULL REFERENCES experiment_sessions(session_id),
            expected_tasks INTEGER NOT NULL CHECK(expected_tasks>0),
            state TEXT NOT NULL CHECK(state IN ('started','complete','interrupted','excluded')),
            reason TEXT NOT NULL DEFAULT '', started_at TEXT NOT NULL, finished_at TEXT)""",
        """CREATE TABLE IF NOT EXISTS experiment_attempts (
            attempt_id INTEGER PRIMARY KEY, task_key TEXT NOT NULL REFERENCES experiment_tasks(task_key),
            session_id TEXT NOT NULL REFERENCES experiment_sessions(session_id),
            group_attempt_id INTEGER REFERENCES experiment_group_attempts(group_attempt_id),
            state TEXT NOT NULL CHECK(state IN ('started','complete','interrupted','excluded')),
            reason TEXT NOT NULL DEFAULT '', started_at TEXT NOT NULL, finished_at TEXT,
            UNIQUE(group_attempt_id,task_key))""",
        """CREATE TABLE IF NOT EXISTS experiment_runs (
            run_id INTEGER PRIMARY KEY, attempt_id INTEGER NOT NULL UNIQUE REFERENCES experiment_attempts(attempt_id),
            status TEXT NOT NULL CHECK(length(status)>0), summary_json TEXT NOT NULL,
            committed_at TEXT NOT NULL)""",
        "CREATE INDEX IF NOT EXISTS experiment_task_order ON experiment_tasks(phase,ordinal)",
        "CREATE INDEX IF NOT EXISTS experiment_attempt_task ON experiment_attempts(task_key,state)",
        "CREATE INDEX IF NOT EXISTS experiment_group_state ON experiment_group_attempts(group_key,state)"
    ]
    for table in values(_EXPERIMENT_CHILD_TABLES)
        push!(statements,"""CREATE TABLE IF NOT EXISTS $table (
            run_id INTEGER NOT NULL REFERENCES experiment_runs(run_id),
            sequence INTEGER NOT NULL CHECK(sequence>0),
            copy_index INTEGER NOT NULL CHECK(copy_index>0),
            payload_json TEXT NOT NULL, PRIMARY KEY(run_id,sequence))""")
    end
    for sql in statements
        SQLite.execute(db,sql)
    end
end

"""
    experiment_open_store(path; fingerprint) -> SQLite.DB

Open a separate experiment schema, explicitly set and verify WAL, FULL
synchronous writes and foreign keys, and lock the numerical fingerprint.
The fingerprint may be any JSON-compatible value and must include the source,
manifest and numerical settings. Session and machine metadata belong in
`experiment_start_session!` and must not enter this identity.
"""
function experiment_open_store(path::AbstractString;fingerprint)
    mkpath(dirname(abspath(path)))
    db=SQLite.DB(path)
    try
        SQLite.execute(db,"PRAGMA busy_timeout=5000")
        SQLite.execute(db,"PRAGMA journal_mode=WAL")
        SQLite.execute(db,"PRAGMA synchronous=FULL")
        SQLite.execute(db,"PRAGMA foreign_keys=ON")
        lowercase(string(only(values(_experiment_store_one(db,"PRAGMA journal_mode")))))=="wal" ||
            error("experiment store requires SQLite WAL mode")
        only(values(_experiment_store_one(db,"PRAGMA synchronous")))==2 ||
            error("experiment store requires SQLite synchronous=FULL")
        only(values(_experiment_store_one(db,"PRAGMA foreign_keys")))==1 ||
            error("experiment store requires SQLite foreign_keys=ON")
        encoded=_canonical_json(fingerprint)
        identity=bytes2hex(sha256(encoded))
        _experiment_store_transaction(db) do
            _experiment_store_schema!(db)
            previous=_experiment_store_one(db,"SELECT * FROM experiment_identity WHERE singleton=1")
            if previous===nothing
                SQLite.execute(db,"INSERT INTO experiment_identity VALUES (1,?,?,?,?)",
                    (EXPERIMENT_STORE_VERSION,identity,encoded,_storage_timestamp()))
            else
                previous["schema_version"]==EXPERIMENT_STORE_VERSION ||
                    throw(ArgumentError("unsupported experiment schema version"))
                previous["fingerprint_hash"]==identity && previous["fingerprint_json"]==encoded ||
                    throw(ArgumentError("numerical experiment fingerprint changed; use a separate store"))
            end
        end
    catch
        DBInterface.close!(db)
        rethrow()
    end
    return db
end

experiment_close_store!(db)=DBInterface.close!(db)

"""
    experiment_save_work!(db, tasks) -> number_added

Persist work before starting any solver. Keys, numerical choices and each
phase's ordinal are immutable. Repeating a phase must supply every saved task
in that phase; new frozen selections may append tasks with unused ordinals.
The input vector's own order is immaterial: its saved ordinals define execution.
"""
function experiment_save_work!(db,tasks)
    rows=[_storage_row(task) for task in tasks]
    keys=Set{String}()
    order=Set{Tuple{String,Int}}()
    for row in rows
        key=string(_storage_required(row,"key"))
        phase=string(_storage_required(row,"phase"))
        ordinal=Int(_storage_required(row,"ordinal"))
        isempty(key) && throw(ArgumentError("task key must not be empty"))
        (phase in ("counting","timing","boundary","initialization","accuracy","stepsize","rate") ||
            occursin(r"^conditioning_[1-9][0-9]*$",phase)) ||
            throw(ArgumentError("unknown experiment phase: $phase"))
        ordinal>0 || throw(ArgumentError("task ordinal must be positive"))
        key in keys && throw(ArgumentError("duplicate task key: $key"))
        (phase,ordinal) in order && throw(ArgumentError("duplicate task ordinal in $phase"))
        push!(keys,key); push!(order,(phase,ordinal))
        row["key"]=key; row["phase"]=phase; row["ordinal"]=ordinal
        row["group_key"]=get(row,"group_key","")===nothing ? "" : string(get(row,"group_key",""))
        phase=="timing" && isempty(row["group_key"]) &&
            throw(ArgumentError("timing tasks require a group key"))
    end
    return _experiment_store_transaction(db) do
        for phase in unique([r["phase"] for r in rows])
            supplied=Set(r["key"] for r in rows if r["phase"]==phase)
            for existing in _experiment_store_rows(db,"SELECT task_key FROM experiment_tasks WHERE phase=?",(phase,))
                existing["task_key"] in supplied || throw(ArgumentError("saved work omitted from phase $phase"))
            end
        end
        added=0
        for row in rows
            encoded=_canonical_json(row)
            existing=_experiment_store_one(db,"SELECT task_json FROM experiment_tasks WHERE task_key=?",(row["key"],))
            if existing!==nothing
                existing["task_json"]==encoded || throw(ArgumentError("saved task changed: $(row["key"])"))
                continue
            end
            if row["phase"]=="timing"
                group=_experiment_store_one(db,"SELECT group_attempt_id FROM experiment_group_attempts WHERE group_key=? LIMIT 1",(row["group_key"],))
                group===nothing || throw(ArgumentError("cannot extend a timing group after it started"))
                SQLite.execute(db,"INSERT OR IGNORE INTO experiment_groups(group_key) VALUES (?)",(row["group_key"],))
            end
            conflict=_experiment_store_one(db,"SELECT task_key FROM experiment_tasks WHERE phase=? AND ordinal=?",(row["phase"],row["ordinal"]))
            conflict===nothing || throw(ArgumentError("saved task ordinal changed"))
            SQLite.execute(db,"INSERT INTO experiment_tasks(task_key,phase,ordinal,group_key,task_json) VALUES (?,?,?,?,?)",
                (row["key"],row["phase"],row["ordinal"],row["group_key"],encoded))
            added+=1
        end
        return added
    end
end

_experiment_session_utc()=Dates.format(Dates.now(Dates.UTC),"yyyy-mm-ddTHH:MM:SS.sss")*"Z"

"""Create a distinct session with an observed UTC start and retained machine metadata."""
function experiment_start_session!(db,metadata;id=nothing)
    encoded=_canonical_json(metadata)
    session=id===nothing ? bytes2hex(sha256(encoded*string(time_ns())*string(rand(UInt)))) : string(id)
    isempty(session) && throw(ArgumentError("session identity must not be empty"))
    _experiment_store_transaction(db) do
        SQLite.execute(db,"INSERT INTO experiment_sessions(session_id,metadata_json,started_at) VALUES (?,?,?)",
            (session,encoded,_experiment_session_utc()))
    end
    return session
end

"""
    experiment_end_session!(db, id; reason="command_closed") -> UTC timestamp

Atomically record an observed close and merge its reason into session metadata.
An already observed end is immutable: repeated closes retain its first time
and reason. Recovery detection never supplies an observed close timestamp.
"""
function experiment_end_session!(db,id;reason="command_closed")
    reason isa AbstractString && !isempty(strip(reason)) || throw(ArgumentError("session close requires a reason"))
    return _experiment_store_transaction(db) do
        row=_experiment_store_one(db,"SELECT ended_at,metadata_json FROM experiment_sessions WHERE session_id=?",(string(id),))
        row===nothing && throw(ArgumentError("unknown experiment session"))
        !ismissing(row["ended_at"]) && return string(row["ended_at"])
        metadata=JSON.parse(row["metadata_json"])
        metadata isa AbstractDict || (metadata=Dict{String,Any}("recorded_metadata"=>metadata))
        metadata["close_reason"]=string(reason)
        stamp=_experiment_session_utc()
        SQLite.execute(db,"UPDATE experiment_sessions SET ended_at=?,metadata_json=? WHERE session_id=?",
            (stamp,_canonical_json(metadata),string(id)))
        return stamp
    end
end

function _experiment_require_session(db,session)
    _experiment_store_one(db,"SELECT session_id FROM experiment_sessions WHERE session_id=?",(string(session),))===nothing &&
        throw(ArgumentError("unknown experiment session"))
    return string(session)
end

function _experiment_exclude_group!(db,group_attempt,reason)
    group=_experiment_store_one(db,"SELECT * FROM experiment_group_attempts WHERE group_attempt_id=?",(group_attempt,))
    group===nothing && throw(ArgumentError("unknown timing group attempt"))
    stamp=_storage_timestamp()
    SQLite.execute(db,"UPDATE experiment_attempts SET state='excluded',reason=?,finished_at=COALESCE(finished_at,?) WHERE group_attempt_id=?",
        (reason,stamp,group_attempt))
    SQLite.execute(db,"UPDATE experiment_group_attempts SET state='excluded',reason=?,finished_at=COALESCE(finished_at,?) WHERE group_attempt_id=?",
        (reason,stamp,group_attempt))
    SQLite.execute(db,"UPDATE experiment_groups SET selected_group_attempt_id=NULL WHERE selected_group_attempt_id=?",(group_attempt,))
    SQLite.execute(db,"""UPDATE experiment_tasks SET selected_attempt_id=NULL,state='pending'
        WHERE task_key IN (SELECT task_key FROM experiment_attempts WHERE group_attempt_id=?)
        AND (selected_attempt_id IS NULL OR selected_attempt_id IN
            (SELECT attempt_id FROM experiment_attempts WHERE group_attempt_id=?))""",(group_attempt,group_attempt))
    return nothing
end

"""Exclude an entire timing group, retaining its runs and an explicit external-event reason."""
function experiment_exclude_group!(db,group_attempt::Integer,reason::AbstractString)
    isempty(strip(reason)) && throw(ArgumentError("group exclusion requires a reason"))
    _experiment_store_transaction(db) do
        _experiment_exclude_group!(db,group_attempt,string(reason))
    end
end

"""
    experiment_recover!(db, session) -> (interrupted_tasks, excluded_groups)

Call once after opening a new session. Unfinished individual attempts retain
an interruption reason; every unfinished timing group is excluded in full.
Completed selections, including cap failures and all complete groups, survive.
No solver checkpoint is resumed and no group is joined across sessions.
Unobserved session ends remain NULL; metadata records when recovery detected
the missing close, separately from a genuinely observed end.
"""
function experiment_recover!(db,session)
    _experiment_require_session(db,session)
    return _experiment_store_transaction(db) do
        groups=_experiment_store_rows(db,"SELECT group_attempt_id FROM experiment_group_attempts WHERE state='started'")
        for group in groups
            _experiment_exclude_group!(db,group["group_attempt_id"],"incomplete timing group at session recovery")
        end
        unfinished=_experiment_store_rows(db,"SELECT attempt_id,task_key FROM experiment_attempts WHERE state='started' AND group_attempt_id IS NULL")
        stamp=_storage_timestamp()
        for row in unfinished
            SQLite.execute(db,"UPDATE experiment_attempts SET state='interrupted',reason=?,finished_at=? WHERE attempt_id=?",
                ("unfinished task at session recovery",stamp,row["attempt_id"]))
            SQLite.execute(db,"UPDATE experiment_tasks SET state='pending' WHERE task_key=? AND selected_attempt_id IS NULL",(row["task_key"],))
        end
        detected=_experiment_session_utc()
        for previous in _experiment_store_rows(db,"SELECT session_id,metadata_json FROM experiment_sessions WHERE session_id<>? AND ended_at IS NULL",(string(session),))
            metadata=JSON.parse(previous["metadata_json"])
            metadata isa AbstractDict || (metadata=Dict{String,Any}("recorded_metadata"=>metadata))
            get!(metadata,"recovery_detected_at",detected)
            get!(metadata,"recovery_session_id",string(session))
            get!(metadata,"interruption_reason","prior session close was not observed; detected at recovery")
            SQLite.execute(db,"UPDATE experiment_sessions SET metadata_json=? WHERE session_id=?",
                (_canonical_json(metadata),previous["session_id"]))
        end
        return (interrupted_tasks=length(unfinished),excluded_groups=length(groups))
    end
end

"""
    experiment_start_group!(db, group_key, session, keys) -> Int or nothing

Start all saved timing members in their persisted order, in one session.
Return `nothing` when an entire valid group is already selected. Repeating
the call within a live session returns that same active group attempt.
"""
function experiment_start_group!(db,group_key,session,keys)
    session=_experiment_require_session(db,session)
    group_key=string(group_key)
    return _experiment_store_transaction(db) do
        group=_experiment_store_one(db,"SELECT * FROM experiment_groups WHERE group_key=?",(group_key,))
        group===nothing && throw(ArgumentError("unknown timing group"))
        saved=_experiment_store_rows(db,"SELECT task_key FROM experiment_tasks WHERE phase='timing' AND group_key=? ORDER BY ordinal",(group_key,))
        string.(collect(keys))==[r["task_key"] for r in saved] ||
            throw(ArgumentError("timing group membership or order differs from saved work"))
        isempty(saved) && throw(ArgumentError("timing group is empty"))
        !ismissing(group["selected_group_attempt_id"]) && return nothing
        active=_experiment_store_one(db,"SELECT * FROM experiment_group_attempts WHERE group_key=? AND state='started'",(group_key,))
        if active!==nothing
            active["session_id"]==session || throw(ArgumentError("recover the interrupted timing group before a new session"))
            return Int(active["group_attempt_id"])
        end
        SQLite.execute(db,"INSERT INTO experiment_group_attempts(group_key,session_id,expected_tasks,state,started_at) VALUES (?,?,?,'started',?)",
            (group_key,session,length(saved),_storage_timestamp()))
        return Int(_experiment_store_one(db,"SELECT last_insert_rowid() AS id")["id"])
    end
end

"""
    experiment_start_task!(db, key, session; group_attempt=nothing) -> Int or nothing

Durably record an attempt before invoking the solver. Completed work returns
`nothing`, even if its solver status is a resource cap. A completed member
of the current live group also returns `nothing`; recovery instead redoes
every member of an excluded group. An unfinished attempt requires recovery.
"""
function experiment_start_task!(db,key,session;group_attempt=nothing)
    session=_experiment_require_session(db,session)
    key=string(key)
    return _experiment_store_transaction(db) do
        task=_experiment_store_one(db,"SELECT * FROM experiment_tasks WHERE task_key=?",(key,))
        task===nothing && throw(ArgumentError("task must be saved before solving"))
        !ismissing(task["selected_attempt_id"]) && return nothing
        if task["phase"]=="timing"
            group_attempt===nothing && throw(ArgumentError("timing tasks require a group attempt"))
            group=_experiment_store_one(db,"SELECT * FROM experiment_group_attempts WHERE group_attempt_id=?",(group_attempt,))
            group!==nothing && group["state"]=="started" && group["session_id"]==session && group["group_key"]==task["group_key"] ||
                throw(ArgumentError("timing group does not match this task and session"))
            existing=_experiment_store_one(db,"SELECT * FROM experiment_attempts WHERE task_key=? AND group_attempt_id=?",(key,group_attempt))
            if existing!==nothing
                existing["state"]=="complete" && return nothing
                throw(ArgumentError("unfinished group member requires whole-group recovery"))
            end
        else
            group_attempt===nothing || throw(ArgumentError("only timing tasks belong to timing group attempts"))
            _experiment_store_one(db,"SELECT attempt_id FROM experiment_attempts WHERE task_key=? AND state='started'",(key,))===nothing ||
                throw(ArgumentError("unfinished task requires recovery"))
        end
        SQLite.execute(db,"INSERT INTO experiment_attempts(task_key,session_id,group_attempt_id,state,started_at) VALUES (?,?,?,'started',?)",
            (key,session,group_attempt===nothing ? missing : Int(group_attempt),_storage_timestamp()))
        attempt=Int(_experiment_store_one(db,"SELECT last_insert_rowid() AS id")["id"])
        SQLite.execute(db,"UPDATE experiment_tasks SET state='started' WHERE task_key=?",(key,))
        return attempt
    end
end

function _experiment_compact_check(value)
    if value isa AbstractDict || value isa NamedTuple
        for (key,child) in pairs(value)
            if string(key) in _EXPERIMENT_EVIDENCE_FIELDS && child isa Union{AbstractArray,AbstractDict,NamedTuple,Tuple} && !isempty(child)
                throw(ArgumentError("store evidence field '$key' through its normalized keyword"))
            end
            _experiment_compact_check(child)
        end
    elseif value isa AbstractArray || value isa Tuple
        foreach(_experiment_compact_check,value)
    end
    return nothing
end

function _experiment_insert_children!(db,kind,run_id,records)
    table=_EXPERIMENT_CHILD_TABLES[kind]
    for (index,record) in enumerate(records)
        row=_storage_row(record)
        kind==:copies && _experiment_compact_check(row)
        copy_index=Int(get(row,"copy_index",kind==:copies ? index : 1))
        copy_index>0 || throw(ArgumentError("copy index must be positive"))
        SQLite.execute(db,"INSERT INTO $table(run_id,sequence,copy_index,payload_json) VALUES (?,?,?,?)",
            (run_id,index,copy_index,_canonical_json(row)))
    end
    return nothing
end

_experiment_crash_hook(hook,stage)=hook===nothing ? nothing : hook(stage)

"""
    experiment_finish_task!(db, attempt, summary; histories=[], models=[],
        trials=[], witnesses=[], copies=[], crash_hook=nothing) -> run_id

Commit a compact summary, each evidence row once, and task completion in one
FULL-synchronous transaction. Evidence entries are Dicts or NamedTuples;
`copy_index` defaults to 1 (or the copy's position for `copies`). Copy summaries
must themselves be compact. Embedded nonempty evidence is rejected, rather
than duplicated or silently dropped. Repeating an acknowledged completion
returns the original run ID only when the compact summary is identical.

The last timing member atomically selects every member and its group. Hook
stages are `:before_transaction`, `:after_run`, `:after_children`,
`:before_group_complete`, `:after_group_complete`, `:before_commit`,
`:during_commit`, and `:after_commit`. `:during_commit` runs in SQLite's native
commit callback; a thrown exception makes SQLite abort and roll back the commit.
`:after_commit` models a lost acknowledgement of an already durable commit.
"""
function experiment_finish_task!(db,attempt::Integer,summary;histories=[],models=[],trials=[],witnesses=[],copies=[],crash_hook=nothing)
    row=_storage_row(summary)
    _experiment_compact_check(row)
    status=string(_storage_required(row,"status"))
    isempty(status) && throw(ArgumentError("solver status must not be empty"))
    encoded=_canonical_json(row)
    _experiment_crash_hook(crash_hook,:before_transaction)
    run_id=_experiment_store_transaction(db;commit_hook=crash_hook) do
        prior=_experiment_store_one(db,"SELECT * FROM experiment_attempts WHERE attempt_id=?",(attempt,))
        prior===nothing && throw(ArgumentError("unknown task attempt"))
        if prior["state"]=="complete"
            run=_experiment_store_one(db,"SELECT run_id,summary_json FROM experiment_runs WHERE attempt_id=?",(attempt,))
            run["summary_json"]==encoded || throw(ArgumentError("completed attempt summary changed"))
            return Int(run["run_id"])
        end
        prior["state"]=="started" || throw(ArgumentError("cannot finish an interrupted or excluded attempt"))
        if !ismissing(prior["group_attempt_id"])
            group=_experiment_store_one(db,"SELECT * FROM experiment_group_attempts WHERE group_attempt_id=?",(prior["group_attempt_id"],))
            group["state"]=="started" && group["session_id"]==prior["session_id"] ||
                throw(ArgumentError("timing group is no longer active in this session"))
        end
        stamp=_storage_timestamp()
        SQLite.execute(db,"INSERT INTO experiment_runs(attempt_id,status,summary_json,committed_at) VALUES (?,?,?,?)",
            (attempt,status,encoded,stamp))
        id=Int(_experiment_store_one(db,"SELECT last_insert_rowid() AS id")["id"])
        _experiment_crash_hook(crash_hook,:after_run)
        for (kind,records) in ((:histories,histories),(:models,models),(:trials,trials),(:witnesses,witnesses),(:copies,copies))
            _experiment_insert_children!(db,kind,id,records)
        end
        _experiment_crash_hook(crash_hook,:after_children)
        SQLite.execute(db,"UPDATE experiment_attempts SET state='complete',finished_at=? WHERE attempt_id=?",(stamp,attempt))
        if ismissing(prior["group_attempt_id"])
            SQLite.execute(db,"UPDATE experiment_tasks SET state='done',selected_attempt_id=? WHERE task_key=?",(attempt,prior["task_key"]))
        else
            group_id=Int(prior["group_attempt_id"])
            group=_experiment_store_one(db,"SELECT * FROM experiment_group_attempts WHERE group_attempt_id=?",(group_id,))
            members=_experiment_store_one(db,"""SELECT COUNT(*) AS n FROM experiment_attempts a
                JOIN experiment_tasks t ON t.task_key=a.task_key
                WHERE a.group_attempt_id=? AND a.state='complete' AND a.session_id=?
                    AND t.phase='timing' AND t.group_key=?""",(group_id,prior["session_id"],group["group_key"]))
            if members["n"]==group["expected_tasks"]
                _experiment_crash_hook(crash_hook,:before_group_complete)
                SQLite.execute(db,"UPDATE experiment_group_attempts SET state='complete',finished_at=? WHERE group_attempt_id=?",(stamp,group_id))
                SQLite.execute(db,"UPDATE experiment_groups SET selected_group_attempt_id=? WHERE group_key=?",(group_id,group["group_key"]))
                SQLite.execute(db,"""UPDATE experiment_tasks SET state='done', selected_attempt_id=
                    (SELECT a.attempt_id FROM experiment_attempts a WHERE a.group_attempt_id=? AND a.task_key=experiment_tasks.task_key)
                    WHERE phase='timing' AND group_key=?""",(group_id,group["group_key"]))
                _experiment_crash_hook(crash_hook,:after_group_complete)
            end
        end
        _experiment_crash_hook(crash_hook,:before_commit)
        return id
    end
    _experiment_crash_hook(crash_hook,:after_commit)
    return run_id
end

"""A forward-only row stream; close it explicitly if abandoning iteration early."""
struct ExperimentStoreRows{Q,F}
    cursor::Q
    transform::F
end
Base.IteratorSize(::Type{<:ExperimentStoreRows})=Base.SizeUnknown()
Base.IteratorEltype(::Type{<:ExperimentStoreRows})=Base.EltypeUnknown()
function Base.iterate(rows::ExperimentStoreRows,state...)
    entry=iterate(rows.cursor,state...)
    entry===nothing && return nothing
    row,next=entry
    return (rows.transform(row),next)
end
DBInterface.close!(rows::ExperimentStoreRows)=DBInterface.close!(rows.cursor)
Base.close(rows::ExperimentStoreRows)=DBInterface.close!(rows)

function _experiment_selected_row(row)
    result=merge(JSON.parse(row.task_json),JSON.parse(row.summary_json))
    result["key"]=string(row.task_key)
    result["task_key"]=string(row.task_key)
    result["run_id"]=Int(row.run_id)
    result["attempt_id"]=Int(row.attempt_id)
    result["session_id"]=string(row.session_id)
    result["group_attempt_id"]=ismissing(row.group_attempt_id) ? nothing : Int(row.group_attempt_id)
    return result
end

"""
    experiment_selected_summaries(db; phase=nothing) -> forward-only iterator

Stream only explicitly selected complete attempts in persisted order, merging
task metadata and compact summaries into flat dictionaries. No child evidence
is read and no newest-attempt heuristic is used. Use `collect` for a vector.
"""
function experiment_selected_summaries(db;phase=nothing)
    sql="""SELECT t.task_key,t.task_json,r.summary_json,r.run_id,a.attempt_id,a.session_id,a.group_attempt_id
        FROM experiment_tasks t JOIN experiment_attempts a ON a.attempt_id=t.selected_attempt_id
        JOIN experiment_runs r ON r.attempt_id=a.attempt_id
        LEFT JOIN experiment_group_attempts g ON g.group_attempt_id=a.group_attempt_id
        LEFT JOIN experiment_groups logical_group ON logical_group.group_key=g.group_key
        WHERE t.state='done' AND a.state='complete' AND
            (a.group_attempt_id IS NULL OR (g.state='complete' AND g.session_id=a.session_id
                AND logical_group.selected_group_attempt_id=g.group_attempt_id))"""
    params=()
    if phase!==nothing
        sql*=" AND t.phase=?"
        params=(string(phase),)
    end
    sql*=" ORDER BY t.phase,t.ordinal"
    return ExperimentStoreRows(DBInterface.execute(db,sql,params),_experiment_selected_row)
end

"""Stream normalized child dictionaries, including run_id, sequence and copy_index."""
function experiment_children(db,kind::Symbol;run_id=nothing)
    haskey(_EXPERIMENT_CHILD_TABLES,kind) || throw(ArgumentError("unknown evidence kind: $kind"))
    table=_EXPERIMENT_CHILD_TABLES[kind]
    sql="SELECT run_id,sequence,copy_index,payload_json FROM $table"
    params=()
    if run_id!==nothing
        sql*=" WHERE run_id=?"
        params=(Int(run_id),)
    end
    sql*=" ORDER BY run_id,sequence"
    transform=row -> merge(JSON.parse(row.payload_json),Dict{String,Any}(
        "run_id"=>Int(row.run_id),"sequence"=>Int(row.sequence),"copy_index"=>Int(row.copy_index)))
    return ExperimentStoreRows(DBInterface.execute(db,sql,params),transform)
end

"""Return compact task dictionaries with state and selected_attempt_id in saved order."""
function experiment_work_status(db;phase=nothing)
    sql="SELECT task_json,state,selected_attempt_id FROM experiment_tasks"
    params=()
    if phase!==nothing
        sql*=" WHERE phase=?"
        params=(string(phase),)
    end
    sql*=" ORDER BY phase,ordinal"
    return [merge(JSON.parse(row["task_json"]),Dict{String,Any}("state"=>row["state"],
        "selected_attempt_id"=>(ismissing(row["selected_attempt_id"]) ? nothing : Int(row["selected_attempt_id"]))))
        for row in _experiment_store_rows(db,sql,params)]
end

"""
    experiment_backup!(db, path) -> path

Take a consistent checkpoint through SQLite's online backup mechanism, including
committed WAL content. The destination must differ from the live main file;
the connection must be outside a transaction. Never copy an active main file.
"""
function experiment_backup!(db,path::AbstractString)
    SQLite.intransaction(db) && throw(ArgumentError("backup requires a completed transaction"))
    source=_experiment_store_one(db,"PRAGMA database_list")
    target=abspath(path)
    live=normpath(realpath(string(source["file"])))
    destination=ispath(target) ? normpath(realpath(target)) : normpath(target)
    if Sys.iswindows()
        live=lowercase(live)
        destination=lowercase(destination)
    end
    destination in (live,live*"-wal",live*"-shm") &&
        throw(ArgumentError("backup destination is the active database"))
    mkpath(dirname(target))
    SQLite.backup(db,target)
    return path
end
