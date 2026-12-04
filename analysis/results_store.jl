"""Open an existing database with SQLite-enforced read-only access."""
function readonly_db(path)
    isfile(path) || throw(ArgumentError("database does not exist: $path"))
    encoded=replace(replace(abspath(path),'\\'=>'/'),"%"=>"%25","?"=>"%3F","#"=>"%23")
    db=SQLite.DB("file:"*encoded*"?mode=ro")
    if SQLite.C.sqlite3_db_readonly(db.handle,"main")!=1
        DBInterface.close!(db)
        error("source database was not opened read-only")
    end
    SQLite.execute(db,"PRAGMA query_only=ON")
    db
end

_nullable(x)=ismissing(x) ? nothing : x
_rowdict(row)=Dict{String,Any}(string(k)=>_nullable(row[k]) for k in propertynames(row))

function query_rows(db,sql,params=())
    stmt=SQLite.Stmt(db,sql;register=false)
    try
        cursor=DBInterface.execute(stmt,params)
        try
            [_rowdict(row) for row in cursor]
        finally
            DBInterface.close!(cursor)
        end
    finally
        DBInterface.close!(stmt)
    end
end
function query_one(db,sql,params=())
    rows=query_rows(db,sql,params)
    isempty(rows) ? nothing : only(rows)
end

function transaction(f,db)
    SQLite.execute(db,"BEGIN IMMEDIATE")
    try
        value=f()
        SQLite.execute(db,"COMMIT")
        value
    catch
        SQLite.intransaction(db) && SQLite.execute(db,"ROLLBACK")
        rethrow()
    end
end

function open_results(path)
    mkpath(dirname(abspath(path)))
    db=SQLite.DB(path)
    try
        SQLite.execute(db,"PRAGMA foreign_keys=ON")
        SQLite.execute(db,"PRAGMA busy_timeout=5000")
        SQLite.execute(db,"PRAGMA journal_mode=WAL")
        SQLite.execute(db,"PRAGMA synchronous=FULL")
        SQLite.execute(db,"PRAGMA cache_size=-4096")
        version=query_one(db,"PRAGMA user_version")["user_version"]
        version in (0,1,2) || throw(ArgumentError("unsupported results schema version: $version"))
        transaction(db) do
            for sql in (
                """CREATE TABLE IF NOT EXISTS instances (
                    instance_id INTEGER PRIMARY KEY,problem TEXT NOT NULL,instance_key TEXT NOT NULL,
                    block TEXT NOT NULL,parameters_json TEXT NOT NULL,data BLOB,
                    UNIQUE(problem,instance_key))""",
                """CREATE TABLE IF NOT EXISTS starts (
                    start_id INTEGER PRIMARY KEY,instance_id INTEGER NOT NULL REFERENCES instances,
                    start_key TEXT NOT NULL,source_start_id INTEGER,x0 BLOB,
                    UNIQUE(instance_id,start_key),UNIQUE(start_id,instance_id))""",
                """CREATE TABLE IF NOT EXISTS settings (
                    setting_id INTEGER PRIMARY KEY,setting_key TEXT NOT NULL UNIQUE,
                    method TEXT NOT NULL,control TEXT,beta_rule TEXT,initialization TEXT NOT NULL,
                    selection_json TEXT NOT NULL DEFAULT '{}',parameters_json TEXT NOT NULL)""",
                """CREATE TABLE IF NOT EXISTS sessions (
                    session_id TEXT PRIMARY KEY,kind TEXT NOT NULL,metadata_json TEXT NOT NULL,
                    started_at TEXT,ended_at TEXT)""",
                """CREATE TABLE IF NOT EXISTS runs (
                    run_id INTEGER PRIMARY KEY,instance_id INTEGER NOT NULL REFERENCES instances,
                    start_id INTEGER NOT NULL,setting_id INTEGER NOT NULL REFERENCES settings,
                    source_run_id INTEGER,source_task_key TEXT,source_session_id TEXT REFERENCES sessions,
                    session_id TEXT NOT NULL REFERENCES sessions,status TEXT NOT NULL,iterations INTEGER,
                    model_solves INTEGER,primary_seconds REAL,inclusive_seconds REAL,process_cpu_seconds REAL,
                    counters_json TEXT NOT NULL,times_json TEXT NOT NULL,caps_json TEXT NOT NULL,
                    final_crit_lower REAL,final_crit_upper REAL,final_interval_json TEXT,
                    final_crit_source TEXT,final_crit_reason TEXT,final_vnorm REAL,
                    final_vnorm_iterate INTEGER,final_vnorm_reason TEXT,last_native_vnorm REAL,last_native_iterate INTEGER,
                    final_f_json TEXT,final_f_reason TEXT,
                    committed_at TEXT,
                    FOREIGN KEY(start_id,instance_id) REFERENCES starts(start_id,instance_id),
                    UNIQUE(instance_id,start_id,setting_id),UNIQUE(source_session_id,source_run_id))""",
                """CREATE TABLE IF NOT EXISTS traces (
                    run_id INTEGER NOT NULL REFERENCES runs ON DELETE CASCADE,sequence INTEGER NOT NULL,
                    k INTEGER NOT NULL,beta REAL,native_lower REAL,native_upper REAL,
                    reference_lower REAL,reference_upper REAL,reference_source TEXT,vnorm_lower REAL,vnorm_upper REAL,
                    F_json TEXT,status TEXT,PRIMARY KEY(run_id,sequence))""",
                "CREATE INDEX IF NOT EXISTS results_runs_setting ON runs(setting_id,instance_id)")
                SQLite.execute(db,sql)
            end
            # Add endpoint storage without altering existing observations.
            fields=Set(row["name"] for row in query_rows(db,"PRAGMA table_info(runs)"))
            "final_x_json" in fields || SQLite.execute(db,"ALTER TABLE runs ADD COLUMN final_x_json TEXT")
            SQLite.execute(db,"PRAGMA user_version=2")
        end
        db
    catch
        DBInterface.close!(db)
        rethrow()
    end
end

function report_rows(db)
    rows=query_rows(db,"""SELECT r.*,i.block,i.instance_key,s.source_start_id AS logical_start_id,
        t.setting_key AS setting FROM runs r JOIN instances i USING(instance_id)
        JOIN starts s USING(start_id) JOIN settings t USING(setting_id)
        WHERE i.problem='P2' ORDER BY i.block,i.instance_key,s.source_start_id,t.setting_key""")
    for row in rows
        row["start_id"]=pop!(row,"logical_start_id")
        for (field,key) in (("counters_json","counters"),("times_json","times"),("caps_json","caps"))
            row[key]=JSON.parse(pop!(row,field))
        end
    end
    rows
end

function trace_rows(db)
    rows=query_rows(db,"""SELECT h.*,i.block,i.instance_key,i.parameters_json,
        s.source_start_id AS start_id,t.setting_key AS setting FROM traces h
        JOIN runs r USING(run_id) JOIN instances i USING(instance_id)
        JOIN starts s USING(start_id) JOIN settings t USING(setting_id)
        WHERE i.problem='P2' ORDER BY i.instance_key,t.setting_key,h.sequence""")
    for row in rows
        row["parameters"]=JSON.parse(pop!(row,"parameters_json"))
    end
    rows
end
