using DataFrames, CSV, JSON

@testset "CSV exports retain large quoted UTF-8 payloads" begin
    P=ProxGradCMOPHM
    mktempdir() do dir
        db=open_db(joinpath(dir,"large_export.db"))
        try
            problem=generate_instance(base_id=0)
            ih=register_instance!(db,problem,generate_starts(problem;count=1))
            eh=ensure_environment!(db,(julia="large export fixture",))
            blob=repeat("λ,\"quoted\"\r\n",350_000)
            for purpose in ("l1","robust")
                params=(;purpose)
                ch,hash_input=make_config_hash("P2","test",params,1e-6,10)
                ensure_config!(db,ch,"P2","test",params,1e-6,10,hash_input)
                insert_run!(db,(instance_hash=ih,start_id=1,config_hash=ch,
                    environment_hash=eh,replicate=1,status=:success,elapsed=.01,
                    iterations=1,f_evals=2,metrics=Dict("large_trace"=>blob)))
            end
            expected=DataFrame(DBInterface.execute(db,"SELECT run_id,payload_json FROM runs"))
            @test minimum(ncodeunits,expected.payload_json)>2^22
            @test export_runs_csv(db,joinpath(dir,"runs.csv"))==2
            for (path,count) in ((joinpath(dir,"runs.csv"),2),)
                # The pinned CSV reader uses 20-bit string lengths. Check large
                # escaped fields independently; JSON contains no literal newlines.
                records=readlines(path)
                @test length(records)==count+1
                for record in records[2:end]
                    run_id=parse(Int,first(split(record,',';limit=2)))
                    original=only(expected.payload_json[expected.run_id.==run_id])
                    quoted='"'*replace(original,"\""=>"\"\"")*'"'
                    intact=occursin(','*quoted*',',record)
                    @test intact
                end
            end
        finally
            DBInterface.close!(db)
        end
    end
end

@testset "Failed CSV writes preserve the destination and clean staging files" begin
    P=ProxGradCMOPHM
    mktempdir() do dir
        path=joinpath(dir,"retained.csv")
        previous="complete,previous\n1,result\n"
        write(path,previous)
        # The first five MiB are flushed before CSV rejects the final nothing.
        rows=DataFrame(value=Any[fill(repeat("x",2^20),5)...,nothing])
        @test_throws ErrorException P._write_csv(path,rows)
        @test read(path,String)==previous
        @test readdir(dir)==["retained.csv"]
        P._write_csv(path,DataFrame(value=["λ,\"quoted\"\r\n",missing]))
        @test isequal(CSV.read(path,DataFrame;ntasks=1,stringtype=String,ignoreemptyrows=false).value,
            ["λ,\"quoted\"\r\n",missing])
        @test readdir(dir)==["retained.csv"]
    end
end

@testset "Configuration identities encode types and field boundaries" begin
    hash(params) = make_config_hash("ALGO", "1.0.0", params, 1e-6, 100)[1]
    @test hash((a="x|b=y",)) != hash((a="x", b="y"))
    @test hash((a=1,)) != hash((a="1",))
    @test hash((a=1,)) != hash((a=1.0,))
    @test hash((a=Dict("x"=>1, "y"=>2),)) == hash((a=Dict("y"=>2, "x"=>1),))
    @test startswith(make_config_hash("ALGO", "1.0.0", (;), 1e-6, 100)[2], "proxgrad-hm-config-v2\n")
    mktempdir() do dir
        db = open_db(joinpath(dir, "identity.db"))
        try
            identity, content = make_config_hash("ALGO", "1.0.0", (a=1,), 1e-6, 100)
            @test_throws ArgumentError ensure_config!(db, identity, "ALGO", "1.0.0",
                (a=2,), 1e-6, 100, content)
        finally
            DBInterface.close!(db)
        end
    end
end

@testset "BigFloat storage preserves a dyadic value and its precision" begin
    mktempdir() do dir
        db = open_db(joinpath(dir, "precision.db"))
        try
            setprecision(BigFloat, 384) do
                bound = BigFloat(1) + BigFloat(2)^(-300)
                hash = ensure_environment!(db, (certificate_bound=bound,))
                rows = DataFrame(DBInterface.execute(db,
                    "SELECT metadata_json FROM environments WHERE environment_hash=?", (hash,)))
                encoded = JSON.parse(rows.metadata_json[1])["certificate_bound"]
                @test encoded isa AbstractDict
                if encoded isa AbstractDict
                    @test encoded["type"] == "BigFloat"
                    @test encoded["precision_bits"] == 384
                    exact = parse(BigInt, encoded["numerator"]) // parse(BigInt, encoded["denominator"])
                    @test exact == Rational{BigInt}(bound)
                    @test BigFloat(exact) == bound
                end
            end
        finally
            DBInterface.close!(db)
        end
    end
end

@testset "Database initialization leaves no active PRAGMA cursor" begin
    mktempdir() do dir
        db = open_db(joinpath(dir, "initialize.db"))
        try
            DBInterface.close!(DBInterface.execute(db, "BEGIN IMMEDIATE"))
            DBInterface.close!(DBInterface.execute(db, "COMMIT"))
            @test DataFrame(DBInterface.execute(db, "PRAGMA foreign_keys"))[1, 1] == 1
            @test DataFrame(DBInterface.execute(db, "PRAGMA user_version"))[1, 1] == 1
        finally
            DBInterface.close!(db)
        end
    end
end

@testset "Full identities and retained run attempts" begin
    mktempdir() do dir
        db = open_db(joinpath(dir, "runs.db"))
        try
            p = generate_instance(base_id=0)
            starts = generate_starts(p; count=1)
            ih = register_instance!(db, p, starts; archive_path="data/fixtures/tiny")
            @test length(ih) == 64
            @test ih == register_instance!(db, p, starts)
            eh = ensure_environment!(db, (julia="test", manifest="fixture"))
            @test length(eh) == 64
            ch, input = make_config_hash("ALGO", "1.0.0", (M=1,), 1e-6, 100)
            @test length(ch) == 64
            ensure_config!(db, ch, "ALGO", "1.0.0", (M=1,), 1e-6, 100, input)
            @test_throws ArgumentError ensure_config!(db, ch, "OTHER", "1.0.0",
                (M=1,), 1e-6, 100, input)
            @test next_attempt(db, ih, 1, ch; environment_hash=eh) == 1
            base = (instance_hash=ih, start_id=1, config_hash=ch,
                    environment_hash=eh, status=:success, iterations=2,
                    f_evals=4, criticality=1e-9)
            for (rep, elapsed) in enumerate((3.0, 1.0, 2.0))
                status = rep == 1 ? :converged : :success
                id = insert_run!(db, merge(base, (replicate=rep, elapsed=elapsed, status=status));
                    iterations=[(k=0, status=:accepted, theta=-1.0)],
                    model_calls=[(k=0, call_id=1, status=:solved, cap=1.0)],
                    trial_records=[(k=0, trial_id=1, status=:accepted, t=1.0)])
                @test id isa Integer
            end
            @test next_attempt(db, ih, 1, ch; environment_hash=eh) == 2
            summary = summarize_runs(db)
            @test nrow(summary) == 1
            @test summary.replicates[1] == 3
            @test summary.converged[1] == 3
            @test summary.median_elapsed[1] == 2.0
            @test export_runs_csv(db, joinpath(dir, "runs.csv")) == 3
            insert_run!(db, merge(base, (replicate=1, elapsed=4.0)); force=true)
            runs = DataFrame(DBInterface.execute(db, "SELECT attempt FROM runs ORDER BY run_id"))
            @test runs.attempt == [1, 1, 1, 2]
            @test export_runs_csv(db, joinpath(dir, "runs.csv")) == 4
            @test_throws ArgumentError insert_run!(db,
                (instance_hash=ih, start_id=1, config_hash=ch,
                 environment_hash=eh, replicate=1))
            @test_throws ArgumentError insert_run!(db,
                merge(base, (replicate=4, elapsed=1.0)))
            @test_throws Exception insert_run!(db,
                merge(base, (replicate=2, attempt=2, elapsed=1.0));
                iterations=[(k=0, status=:accepted), (k=0, status=:accepted)])
            after = DataFrame(DBInterface.execute(db, "SELECT COUNT(*) AS n FROM runs"))
            @test after.n[1] == 4
            for table in ("instances", "starts", "configs", "environments", "runs",
                          "iterations", "model_calls", "trial_records")
                @test nrow(DataFrame(DBInterface.execute(db,
                    "SELECT name FROM sqlite_master WHERE type='table' AND name=?", (table,)))) == 1
            end
        finally
            DBInterface.close!(db)
        end
    end
end

@testset "Existing results survive storage schema initialization" begin
    mktempdir() do dir
        path = joinpath(dir, "existing.db")
        db = ProxGradCMOPHM.SQLite.DB(path)
        ch = "0123456789ab"
        DBInterface.execute(db, """
            CREATE TABLE configs (config_hash TEXT PRIMARY KEY, method TEXT NOT NULL,
                version TEXT NOT NULL, params_json TEXT NOT NULL, eps REAL NOT NULL,
                maxiter INTEGER NOT NULL, hash_input TEXT NOT NULL, created_at TEXT NOT NULL)
        """)
        DBInterface.execute(db, """
            INSERT INTO configs VALUES (?, 'FIXTURE', '1.0.0', '{}', 1e-6, 10, 'fixture', 'test')
        """, (ch,))
        DBInterface.execute(db, """
            CREATE TABLE results (config_hash TEXT NOT NULL, problem TEXT NOT NULL,
                dimension INTEGER NOT NULL, init_point TEXT NOT NULL, run_id TEXT NOT NULL,
                converged INTEGER NOT NULL, iterations INTEGER, f_evals INTEGER,
                cpu_time REAL, flag TEXT, created_at TEXT NOT NULL,
                PRIMARY KEY(config_hash, problem, dimension, init_point))
        """)
        DBInterface.execute(db, """
            INSERT INTO results VALUES (?, 'P1', 2, 'x0', 'fixture', 1, 1, 2, 0.1, 'converged', 'test')
        """, (ch,))
        DBInterface.close!(db)
        reopened = open_db(path)
        try
            @test is_done(reopened, ch, "P1", 2, "x0")
            @test export_results_csv(reopened, joinpath(dir, "existing.csv")) == 1
        finally
            DBInterface.close!(reopened)
        end
    end
end
