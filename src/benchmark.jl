# benchmark.jl — Database infrastructure for experiment management
#
# Provides: SQLite DB setup, content-addressable config hashing, CRUD operations,
# CSV export, and summary printing. Shared across all scripts (s10–s70).
#
# DB file: results/experiments.db (single file for ALL experiments)
# Storage: SQLite with WAL mode for concurrent read safety.
#
# Usage:
#   db = open_db()                                  # open or create DB
#   hash, input = make_config_hash("ALGO", "1.0.0", params, eps, maxiter)
#   ensure_config!(db, hash, "ALGO", "1.0.0", params, eps, maxiter, input)
#   is_done(db, hash, "P1", 10000, "v1")            # check if result exists
#   insert_result!(db, hash, "P1", 10000, "v1", run_id, result)
#   insert_history!(db, hash, "P1", 10000, "v1", result.history)
#   export_results_csv(db, "results/export.csv")
#   print_summary(db, tee, ["ALGO1", "ALGO2"])

# Dependencies: loaded by the module file (src/ProxGradCMOPHM.jl).
# If using this file standalone, uncomment:
# using SQLite, SHA, DBInterface, JSON, DataFrames, CSV, Dates, Printf, Statistics

# ============================================================================
# Database Location
# ============================================================================

"""
    default_db_path() -> String

Location of the experiments database: `results/experiments.db` under the
package root, wherever the repository is cloned.
"""
default_db_path() = joinpath(pkgdir(@__MODULE__), "results", "experiments.db")

# ============================================================================
# Database Setup
# ============================================================================

"""
    open_db(path=default_db_path()) -> SQLite.DB

Open (or create) the experiments database. Creates tables if they don't exist.
Enables WAL mode for safe concurrent reads.
"""
function open_db(path::String=default_db_path())
    mkpath(dirname(path))
    db = SQLite.DB(path)
    try
        # These PRAGMAs can return a row. SQLite.execute always finalizes its
        # statement, whereas an unconsumed DBInterface cursor blocks COMMIT.
        SQLite.execute(db, "PRAGMA journal_mode=WAL")
        SQLite.execute(db, "PRAGMA foreign_keys=ON")
        SQLite.execute(db, "PRAGMA busy_timeout=5000")
        _create_tables!(db)
        _create_p2_tables!(db)
    catch
        DBInterface.close!(db)
        rethrow()
    end
    return db
end

function _create_tables!(db)
    # Algorithm configuration identity
    DBInterface.execute(db, """
        CREATE TABLE IF NOT EXISTS configs (
            config_hash TEXT PRIMARY KEY,
            method      TEXT NOT NULL,
            version     TEXT NOT NULL,
            params_json TEXT NOT NULL,
            eps         REAL NOT NULL,
            maxiter     INTEGER NOT NULL,
            hash_input  TEXT NOT NULL,
            created_at  TEXT NOT NULL
        )
    """)

    # One row per solver call
    DBInterface.execute(db, """
        CREATE TABLE IF NOT EXISTS results (
            config_hash TEXT NOT NULL,
            problem     TEXT NOT NULL,
            dimension   INTEGER NOT NULL,
            init_point  TEXT NOT NULL,
            run_id      TEXT NOT NULL,
            converged   INTEGER NOT NULL,
            iterations  INTEGER,
            f_evals     INTEGER,
            cpu_time    REAL,
            flag        TEXT,
            created_at  TEXT NOT NULL,
            -- ── Project-specific columns (add below) ────────────────
            -- residual    REAL,
            -- psnr        REAL,
            PRIMARY KEY (config_hash, problem, dimension, init_point),
            FOREIGN KEY (config_hash) REFERENCES configs(config_hash)
        )
    """)

    # Per-iteration history (only for tracked runs)
    DBInterface.execute(db, """
        CREATE TABLE IF NOT EXISTS history (
            config_hash TEXT NOT NULL,
            problem     TEXT NOT NULL,
            dimension   INTEGER NOT NULL,
            init_point  TEXT NOT NULL,
            k           INTEGER NOT NULL,
            f_evals     INTEGER,
            elapsed     REAL,
            -- ── Project-specific tracking columns (add below) ───────
            -- norm_Fk     REAL,
            -- alpha_k     REAL,
            -- norm_dk     REAL,
            -- bt_steps    INTEGER,
            PRIMARY KEY (config_hash, problem, dimension, init_point, k),
            FOREIGN KEY (config_hash, problem, dimension, init_point)
                REFERENCES results(config_hash, problem, dimension, init_point)
        )
    """)
end

# ============================================================================
# Config Hashing
# ============================================================================

"""
    make_config_hash(method, version, params, eps, maxiter)
    -> (hash::String, hash_input::String)

Content-addressable experiment ID. The SAME NamedTuple `params` must be
both hashed here AND splatted to the solver — zero divergence possible.

Input format: `proxgrad-hm-config-v2` header followed by typed, UTF-8
byte-length-prefixed records, with map keys sorted canonically.
Output: all 64 hex characters of SHA-256. Stored rows remain readable.
"""
function make_config_hash(method::String, version::String, params::NamedTuple,
                          eps::Float64, maxiter::Int)
    content = (; method, version, params, eps, maxiter)
    input = "proxgrad-hm-config-v2\n" * _typed_config_value(content)
    hash = bytes2hex(sha256(input))
    return (hash, input)
end

_typed_config_frame(tag, content) = string(ncodeunits(tag)) * ":" * tag *
    string(ncodeunits(content)) * ":" * content

function _typed_config_value(value)
    if value === nothing
        return _typed_config_frame("nothing", "")
    elseif value === missing
        return _typed_config_frame("missing", "")
    elseif value isa BigFloat || value isa Rational
        return _typed_config_frame(string(typeof(value)), _canonical_json(value))
    elseif value isa AbstractFloat
        return _typed_config_frame(string(typeof(value)), bitstring(value))
    elseif value isa Bool || value isa Integer
        return _typed_config_frame(string(typeof(value)), string(value))
    elseif value isa AbstractString
        return _typed_config_frame("string", String(value))
    elseif value isa Symbol
        return _typed_config_frame("symbol", string(value))
    elseif value isa NamedTuple || value isa AbstractDict
        fields = sort(collect(pairs(value)); by=pair -> string(first(pair)))
        names = string.(first.(fields))
        length(unique(names)) == length(names) || throw(ArgumentError("duplicate canonical config keys"))
        all(k isa Union{Symbol,AbstractString} for k in first.(fields)) ||
            throw(ArgumentError("configuration map keys must be strings or symbols"))
        content = join((_typed_config_frame("key", string(k)) * _typed_config_value(v) for (k, v) in fields))
        return _typed_config_frame("map", content)
    elseif value isa AbstractArray
        content = _typed_config_value(size(value)) * join(_typed_config_value(v) for v in value)
        return _typed_config_frame("array:" * string(eltype(value)), content)
    elseif value isa Tuple
        return _typed_config_frame("tuple", join(_typed_config_value(v) for v in value))
    else
        throw(ArgumentError("unsupported configuration identity type: $(typeof(value))"))
    end
end

# ============================================================================
# Config Registry
# ============================================================================

"""
    ensure_config!(db, hash, method, version, params, eps, maxiter, hash_input)

Insert config into the `configs` table if it doesn't already exist.
"""
function ensure_config!(db, hash::String, method::String, version::String,
                        params::NamedTuple, eps::Float64, maxiter::Int,
                        hash_input::String)
    expected_hash, expected_input = make_config_hash(method, version, params, eps, maxiter)
    if length(hash) == 64
        hash == expected_hash && hash_input == expected_input ||
            throw(ArgumentError("configuration fields do not match their canonical hash input"))
    end
    params_json = _canonical_json(Dict(pairs(params)))
    existing = DBInterface.execute(db,
        "SELECT * FROM configs WHERE config_hash = ?", (hash,)) |> DataFrame
    if nrow(existing) > 0
        row = existing[1, :]
        row.method == method && row.version == version &&
        row.eps == eps && row.maxiter == maxiter && row.hash_input == hash_input &&
        _canonical_json(JSON.parse(row.params_json)) == params_json ||
            throw(ArgumentError("config hash already identifies different configuration content"))
        return hash
    end
    length(hash) == 64 && hash == expected_hash && hash_input == expected_input ||
        throw(ArgumentError("new configurations require a full SHA-256 identity"))
    DBInterface.execute(db, """
        INSERT INTO configs (config_hash, method, version, params_json, eps, maxiter, hash_input, created_at)
        VALUES (?, ?, ?, ?, ?, ?, ?, ?)
    """, (hash, method, version, params_json, eps, maxiter, hash_input,
          Dates.format(now(), "yyyy-mm-dd HH:MM:SS")))
    return hash
end

# ============================================================================
# Result CRUD
# ============================================================================

"""
    is_done(db, config_hash, problem, dimension, init_point) -> Bool

Check if a result row exists for this (config, problem, dim, init) combination.
"""
function is_done(db, hash::String, problem::String, dim::Int, init::String)
    r = DBInterface.execute(db,
        "SELECT 1 FROM results WHERE config_hash=? AND problem=? AND dimension=? AND init_point=?",
        (hash, problem, dim, init)) |> DataFrame
    return nrow(r) > 0
end

"""
    insert_result!(db, config_hash, problem, dimension, init_point, run_id, result)

Insert or replace a result row. `result` must be a `SolverResult` (or have
the same field names).
"""
function insert_result!(db, hash::String, problem::String, dim::Int,
                        init::String, run_id::String, result)
    DBInterface.execute(db, """
        INSERT OR REPLACE INTO results
            (config_hash, problem, dimension, init_point, run_id,
             converged, iterations, f_evals, cpu_time, flag, created_at)
        VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?)
    """, (hash, problem, dim, init, run_id,
          result.converged ? 1 : 0, result.iterations, result.f_evals,
          result.cpu_time, string(result.flag),
          Dates.format(now(), "yyyy-mm-dd HH:MM:SS")))
    # ── Project-specific columns: update the INSERT and VALUES above ─────
end

"""
    insert_history!(db, config_hash, problem, dimension, init_point, history)

Bulk-insert per-iteration history records. Deletes existing history for this
combination first (safe for re-runs with --force).
"""
function insert_history!(db, hash::String, problem::String, dim::Int,
                         init::String, history::Vector{IterRecord})
    isempty(history) && return

    # Delete existing history for this combination
    DBInterface.execute(db, """
        DELETE FROM history
        WHERE config_hash=? AND problem=? AND dimension=? AND init_point=?
    """, (hash, problem, dim, init))

    # Bulk insert
    for h in history
        DBInterface.execute(db, """
            INSERT INTO history
                (config_hash, problem, dimension, init_point, k, f_evals, elapsed)
            VALUES (?, ?, ?, ?, ?, ?, ?)
        """, (hash, problem, dim, init, h.k, h.f_evals, h.elapsed))
        # ── Project-specific columns: update the INSERT and VALUES above ─
    end
end

# ============================================================================
# Export & Summary
# ============================================================================

# CSV 0.10 reserves up to three times a string's UTF-8 bytes before escaping
# quotes, even though the final field can be smaller. Bound every row, rather
# than assuming a fixed-size trace, and retain the default minimum for small data.
function _csv_buffer_size(rows::AbstractDataFrame)
    cell_bound(value)=3ncodeunits(string(value))+3
    largest=sum(cell_bound,names(rows);init=64)
    for row in eachrow(rows)
        largest=max(largest,sum(cell_bound,row;init=64))
    end
    max(2^22,largest)
end

"""Write complete CSV output before replacing a previously exported file."""
function _write_csv(path::AbstractString,rows::AbstractDataFrame)
    destination=abspath(path)
    mkpath(dirname(destination))
    temporary,io=mktemp(dirname(destination))
    try
        CSV.write(io,rows;bufsize=_csv_buffer_size(rows))
        close(io)
        # Same-directory rename replaces the file without first deleting it.
        # Keep force=false so a failed replacement cannot fall back to removing
        # the destination before copying (e.g. if Windows has the file locked).
        Base.Filesystem.rename(temporary,destination)
    finally
        isopen(io) && close(io)
        isfile(temporary) && rm(temporary)
    end
    path
end

"""
    export_results_csv(db, path) -> Int

Export all results (joined with configs) to a CSV file. Returns row count.
"""
function export_results_csv(db, path::String)
    df = DBInterface.execute(db, """
        SELECT c.method, c.version, c.params_json, c.eps, c.maxiter,
               r.problem, r.dimension, r.init_point,
               r.converged, r.iterations, r.f_evals, r.cpu_time, r.flag,
               r.run_id, r.created_at
        FROM results r
        JOIN configs c ON r.config_hash = c.config_hash
        ORDER BY c.method, r.problem, r.dimension, r.init_point
    """) |> DataFrame
    _write_csv(path, df)
    return nrow(df)
end

"""
    print_summary(db, tee, method_order)

Print aggregate statistics per method to the TeeIO stream.
"""
function print_summary(db, tee, method_order::Vector{String})
    println(tee, "\n" * "=" ^ 70)
    println(tee, "  Summary")
    println(tee, "=" ^ 70)

    @printf(tee, "\n  %-12s  %6s  %6s  %7s  %8s  %8s  %8s\n",
            "Method", "Total", "Conv", "Rate%", "Med_IT", "Med_FE", "Med_CPU")
    println(tee, "  " * "-" ^ 62)

    for m in method_order
        df = DBInterface.execute(db, """
            SELECT r.converged, r.iterations, r.f_evals, r.cpu_time
            FROM results r JOIN configs c ON r.config_hash = c.config_hash
            WHERE c.method = ?
        """, (m,)) |> DataFrame

        nrow(df) == 0 && continue
        n_total = nrow(df)
        conv = filter(r -> r.converged == 1, df)
        n_conv = nrow(conv)
        rate = 100.0 * n_conv / n_total
        med_it  = n_conv > 0 ? median(conv.iterations) : NaN
        med_fe  = n_conv > 0 ? median(conv.f_evals) : NaN
        med_cpu = n_conv > 0 ? median(conv.cpu_time) : NaN

        @printf(tee, "  %-12s  %6d  %6d  %6.1f%%  %8.0f  %8.0f  %8.4f\n",
                m, n_total, n_conv, rate, med_it, med_fe, med_cpu)
    end

    println(tee, "  " * "-" ^ 62)
    println(tee, "  DB: $(default_db_path())")
end

# The result/history tables and immutable run-attempt tables use separate schemas.
function _create_p2_tables!(db)
    statements = [
        """
        CREATE TABLE IF NOT EXISTS instances (
            instance_hash TEXT PRIMARY KEY CHECK(length(instance_hash)=64),
            block TEXT NOT NULL, d INTEGER NOT NULL, q INTEGER NOT NULL, m INTEGER NOT NULL,
            metadata_json TEXT NOT NULL, archive_path TEXT NOT NULL, created_at TEXT NOT NULL)
        """,
        """
        CREATE TABLE IF NOT EXISTS starts (
            instance_hash TEXT NOT NULL, start_id INTEGER NOT NULL CHECK(start_id>0),
            start_hash TEXT NOT NULL CHECK(length(start_hash)=64),
            spatial_json TEXT NOT NULL, flat_json TEXT NOT NULL,
            PRIMARY KEY(instance_hash,start_id),
            FOREIGN KEY(instance_hash) REFERENCES instances(instance_hash))
        """,
        """
        CREATE TABLE IF NOT EXISTS environments (
            environment_hash TEXT PRIMARY KEY CHECK(length(environment_hash)=64),
            metadata_json TEXT NOT NULL, created_at TEXT NOT NULL)
        """,
        """
        CREATE TABLE IF NOT EXISTS runs (
            run_id INTEGER PRIMARY KEY,
            instance_hash TEXT NOT NULL, start_id INTEGER NOT NULL,
            config_hash TEXT NOT NULL, environment_hash TEXT NOT NULL,
            replicate INTEGER NOT NULL CHECK(replicate BETWEEN 1 AND 3),
            attempt INTEGER NOT NULL CHECK(attempt>0),
            status TEXT NOT NULL CHECK(length(status)>0),
            elapsed REAL NOT NULL CHECK(elapsed>=0),
            iterations INTEGER NOT NULL, f_evals INTEGER NOT NULL,
            payload_json TEXT NOT NULL, created_at TEXT NOT NULL,
            UNIQUE(instance_hash,start_id,config_hash,environment_hash,attempt,replicate),
            FOREIGN KEY(instance_hash,start_id) REFERENCES starts(instance_hash,start_id),
            FOREIGN KEY(config_hash) REFERENCES configs(config_hash),
            FOREIGN KEY(environment_hash) REFERENCES environments(environment_hash))
        """,
        """
        CREATE TABLE IF NOT EXISTS iterations (
            run_id INTEGER NOT NULL, k INTEGER NOT NULL,
            status TEXT NOT NULL CHECK(length(status)>0), payload_json TEXT NOT NULL,
            PRIMARY KEY(run_id,k), FOREIGN KEY(run_id) REFERENCES runs(run_id))
        """,
        """
        CREATE TABLE IF NOT EXISTS model_calls (
            run_id INTEGER NOT NULL, k INTEGER NOT NULL, call_id INTEGER NOT NULL,
            status TEXT NOT NULL CHECK(length(status)>0), payload_json TEXT NOT NULL,
            PRIMARY KEY(run_id,k,call_id), FOREIGN KEY(run_id) REFERENCES runs(run_id))
        """,
        """
        CREATE TABLE IF NOT EXISTS trial_records (
            run_id INTEGER NOT NULL, k INTEGER NOT NULL, trial_id INTEGER NOT NULL,
            status TEXT NOT NULL CHECK(length(status)>0), payload_json TEXT NOT NULL,
            PRIMARY KEY(run_id,k,trial_id), FOREIGN KEY(run_id) REFERENCES runs(run_id))
        """,
        """
        CREATE VIEW run_aggregates AS
        WITH ranked AS (
            SELECT *,
                ROW_NUMBER() OVER (PARTITION BY instance_hash,start_id,config_hash,environment_hash,attempt
                    ORDER BY elapsed,replicate) AS elapsed_rank,
                ROW_NUMBER() OVER (PARTITION BY instance_hash,start_id,config_hash,environment_hash,attempt
                    ORDER BY iterations,replicate) AS iterations_rank,
                ROW_NUMBER() OVER (PARTITION BY instance_hash,start_id,config_hash,environment_hash,attempt
                    ORDER BY f_evals,replicate) AS f_evals_rank
            FROM runs
        )
        SELECT instance_hash,start_id,config_hash,environment_hash,attempt,
            COUNT(*) AS replicates,
            SUM(CASE WHEN status IN ('success','converged') THEN 1 ELSE 0 END) AS converged,
            AVG(CASE WHEN elapsed_rank=2 THEN elapsed END) AS median_elapsed,
            AVG(CASE WHEN iterations_rank=2 THEN iterations END) AS median_iterations,
            AVG(CASE WHEN f_evals_rank=2 THEN f_evals END) AS median_f_evals
        FROM ranked
        GROUP BY instance_hash,start_id,config_hash,environment_hash,attempt
        HAVING COUNT(*)=3
        """
    ]
    SQLite.execute(db, "BEGIN IMMEDIATE")
    try
        # A view contains no run data; refresh its definition on additive migration.
        SQLite.execute(db, "DROP VIEW IF EXISTS run_aggregates")
        for statement in statements
            SQLite.execute(db, statement)
        end
        SQLite.execute(db, "PRAGMA user_version=1")
        SQLite.execute(db, "COMMIT")
    catch
        SQLite.execute(db, "ROLLBACK")
        rethrow()
    end
    return nothing
end

_storage_timestamp() = Dates.format(now(), "yyyy-mm-ddTHH:MM:SS.sss")
_storage_row(row) = Dict{String,Any}(string(k) => v for (k, v) in pairs(row))

function _storage_required(row, key)
    haskey(row, key) || throw(ArgumentError("missing required field: $key"))
    return row[key]
end

function _storage_status(row)
    status = _storage_required(row, "status")
    status isa Union{AbstractString,Symbol} && !isempty(string(status)) ||
        throw(ArgumentError("status must be a nonempty string or symbol"))
    return string(status)
end

"""
    register_instance!(db, problem, starts; archive_path="") -> instance_hash

Register an immutable instance and its numbered starts atomically. Repeated
registration is idempotent; an existing start number cannot change identity.
Archive references are repository relative so the DB remains portable.
"""
function register_instance!(db, problem::P2Problem, starts; archive_path="")
    isabspath(archive_path) && throw(ArgumentError("archive_path must be repository relative"))
    isempty(archive_path) || resolve_archive_path(archive_path)
    identity = instance_hash(problem)
    DBInterface.execute(db, "BEGIN IMMEDIATE")
    try
        DBInterface.execute(db, """
            INSERT OR IGNORE INTO instances
                (instance_hash,block,d,q,m,metadata_json,archive_path,created_at)
            VALUES (?,?,?,?,?,?,?,?)
        """, (identity, string(problem.block), problem.d, problem.q, problem.m,
              _canonical_json(_problem_metadata(problem)), archive_path, _storage_timestamp()))
        if !isempty(archive_path)
            old = DataFrame(DBInterface.execute(db,
                "SELECT archive_path FROM instances WHERE instance_hash=?", (identity,)))
            if isempty(old.archive_path[1])
                DBInterface.execute(db, "UPDATE instances SET archive_path=? WHERE instance_hash=?",
                    (archive_path, identity))
            end
        end
        for (start_id, point) in enumerate(starts)
            length(point.s) == problem.d && length(point.z) == problem.q ||
                throw(ArgumentError("start dimensions do not match the instance"))
            hash = start_hash(point)
            previous = DataFrame(DBInterface.execute(db,
                "SELECT start_hash FROM starts WHERE instance_hash=? AND start_id=?",
                (identity, start_id)))
            if nrow(previous) > 0
                previous.start_hash[1] == hash ||
                    throw(ArgumentError("start number already identifies different coordinates"))
            else
                DBInterface.execute(db, """
                    INSERT INTO starts (instance_hash,start_id,start_hash,spatial_json,flat_json)
                    VALUES (?,?,?,?,?)
                """, (identity, start_id, hash, _canonical_json(point.s), _canonical_json(point.z)))
            end
        end
        DBInterface.execute(db, "COMMIT")
    catch
        DBInterface.execute(db, "ROLLBACK")
        rethrow()
    end
    return identity
end

"""Register a canonical NamedTuple/Dict environment description and return its full hash."""
function ensure_environment!(db, row)
    metadata = _canonical_json(_storage_row(row))
    identity = bytes2hex(sha256("proxgrad-hm-environment-v1\n" * metadata))
    DBInterface.execute(db, """
        INSERT OR IGNORE INTO environments (environment_hash,metadata_json,created_at)
        VALUES (?,?,?)
    """, (identity, metadata, _storage_timestamp()))
    return identity
end

"""
    next_attempt(db, instance_hash, start_id, config_hash; environment_hash="")

Return the next unused attempt for a case. Compute this once and pass it to
each of the three replicate rows when retaining a forced rerun.
"""
function next_attempt(db, instance_hash, start_id, config_hash; environment_hash="")
    sql = "SELECT COALESCE(MAX(attempt),0)+1 AS next FROM runs WHERE instance_hash=? AND start_id=? AND config_hash=?"
    values = Any[instance_hash, start_id, config_hash]
    if !isempty(environment_hash)
        sql *= " AND environment_hash=?"
        push!(values, environment_hash)
    end
    return Int(DataFrame(DBInterface.execute(db, sql, Tuple(values))).next[1])
end

function _insert_run_records!(db, table, run_id, records)
    for (index, record) in enumerate(records)
        row = _storage_row(record)
        k = Int(_storage_required(row, "k"))
        status = _storage_status(row)
        if table == "iterations"
            DBInterface.execute(db, """
                INSERT INTO iterations (run_id,k,status,payload_json) VALUES (?,?,?,?)
            """, (run_id, k, status, _canonical_json(row)))
        else
            id_field = table == "model_calls" ? "call_id" : "trial_id"
            local_id = Int(get(row, id_field, index))
            # Both table and column are internal constants, never caller SQL.
            DBInterface.execute(db, "INSERT INTO $table (run_id,k,$id_field,status,payload_json) VALUES (?,?,?,?,?)",
                (run_id, k, local_id, status, _canonical_json(row)))
        end
    end
    return nothing
end

"""
    insert_run!(db, row; iterations=[], model_calls=[], trial_records=[], force=false) -> run_id

`row` is a NamedTuple or Dict and requires `instance_hash`, `start_id`,
`config_hash`, `environment_hash`, `replicate` (1:3), and nonempty `status`.
Optional fields are `attempt=1`, `elapsed=0`, `iterations=0`, and `f_evals=0`.
All fields are retained in JSON. Each history row requires `k` and `status`;
model/trial rows may also specify `call_id`/`trial_id`. The run and every
history are committed together. Duplicates fail; `force=true` allocates a
new attempt on a duplicate without replacing the earlier run. For a full
three-replicate rerun, pass a shared explicit `next_attempt` instead.
"""
function insert_run!(db, record; iterations=[], model_calls=[], trial_records=[], force=false)
    row = _storage_row(record)
    instance = string(_storage_required(row, "instance_hash"))
    start_id = Int(_storage_required(row, "start_id"))
    config = string(_storage_required(row, "config_hash"))
    environment = string(_storage_required(row, "environment_hash"))
    replicate = Int(_storage_required(row, "replicate"))
    1 <= replicate <= 3 || throw(ArgumentError("replicate must lie in 1:3"))
    status = _storage_status(row)
    attempt = Int(get(row, "attempt", 1))
    attempt > 0 || throw(ArgumentError("attempt must be positive"))
    elapsed = Float64(get(row, "elapsed", get(row, "cpu_time", 0.0)))
    isfinite(elapsed) && elapsed >= 0 || throw(ArgumentError("elapsed must be finite and nonnegative"))
    DBInterface.execute(db, "BEGIN IMMEDIATE")
    try
        existing = DataFrame(DBInterface.execute(db, """
            SELECT run_id FROM runs WHERE instance_hash=? AND start_id=? AND config_hash=?
                AND environment_hash=? AND attempt=? AND replicate=?
        """, (instance, start_id, config, environment, attempt, replicate)))
        if nrow(existing) > 0
            force || throw(ArgumentError("run already exists; retain reruns under a new attempt"))
            attempt = next_attempt(db, instance, start_id, config; environment_hash=environment)
        end
        row["attempt"] = attempt
        row["elapsed"] = elapsed
        DBInterface.execute(db, """
            INSERT INTO runs
                (instance_hash,start_id,config_hash,environment_hash,replicate,attempt,
                 status,elapsed,iterations,f_evals,payload_json,created_at)
            VALUES (?,?,?,?,?,?,?,?,?,?,?,?)
        """, (instance, start_id, config, environment, replicate, attempt, status, elapsed,
              Int(get(row, "iterations", 0)), Int(get(row, "f_evals", 0)),
              _canonical_json(row), _storage_timestamp()))
        run_id = Int(DataFrame(DBInterface.execute(db,
            "SELECT last_insert_rowid() AS run_id")).run_id[1])
        _insert_run_records!(db, "iterations", run_id, iterations)
        _insert_run_records!(db, "model_calls", run_id, model_calls)
        _insert_run_records!(db, "trial_records", run_id, trial_records)
        DBInterface.execute(db, "COMMIT")
        return run_id
    catch
        DBInterface.execute(db, "ROLLBACK")
        rethrow()
    end
end

"""Export every retained replicate and attempt, joined to configuration and instance fields."""
function export_runs_csv(db, path::AbstractString)
    rows = DataFrame(DBInterface.execute(db, """
        SELECT r.*, i.block,i.d,i.q,i.m,c.method,c.version,c.params_json,c.eps,c.maxiter
        FROM runs r JOIN instances i USING(instance_hash) JOIN configs c USING(config_hash)
        ORDER BY r.instance_hash,r.start_id,r.config_hash,r.environment_hash,r.attempt,r.replicate
    """))
    _write_csv(path, rows)
    return nrow(rows)
end

"""Return the median aggregate view, restricted to complete three-replicate attempts."""
summarize_runs(db) = DataFrame(DBInterface.execute(db, """
    SELECT * FROM run_aggregates
    ORDER BY instance_hash,start_id,config_hash,environment_hash,attempt
"""))
