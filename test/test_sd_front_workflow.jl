using Test

@testset "Separate certified front workflow is available" begin
    @test isfile(joinpath(@__DIR__,"..","analysis","sd_front_workflow.jl"))
end

if isfile(joinpath(@__DIR__,"..","analysis","sd_front_workflow.jl")) &&
        isfile(joinpath(@__DIR__,"..","analysis","SDFront.jl"))
    isdefined(@__MODULE__,:SDFront) || include(joinpath(@__DIR__,"..","analysis","SDFront.jl"))
    const SDFW=SDFront

    function front_source_fixture(path;missing_point=false)
        db=SDFW.NR.open_results(path)
        p=ProxGradCMOPHM.euclidean_instance(:SD)
        data=ProxGradCMOPHM.euclidean_data(p)
        try
            SDFW.SQLite.execute(db,"INSERT INTO instances(instance_id,problem,instance_key,block,parameters_json,data) VALUES (1,'P1','stored-sd','sd','{}',?)",
                (Vector{UInt8}(codeunits(SDFW.JSON.json(data))),))
            SDFW.SQLite.execute(db,"INSERT INTO sessions(session_id,kind,metadata_json) VALUES ('fixture','fixture','{}')")
            for (id,method,key,t,excess) in ((1,"core","explicit_n3_spectral",.25,.125),
                    (2,"scalarization","scalarization:sd:1",.75,.25),
                    (3,"core","explicit_n3_spectral",.5,.375))
                SDFW.SQLite.execute(db,"INSERT INTO starts(start_id,instance_id,start_key,source_start_id) VALUES (?,1,?,?)",(id,string(id),id))
                tid=id==3 ? 1 : id
                id==3 || SDFW.SQLite.execute(db,"INSERT INTO settings(setting_id,setting_key,method,initialization,parameters_json) VALUES (?,?,?,'G0','{}')",(tid,key,method))
                x=copy(p.lower);x[1]=1+2t;x[2]+=excess
                snapshot=SDFW.JSON.json(SDFW.exact_json.(x))
                SDFW.SQLite.execute(db,"""INSERT INTO runs(run_id,instance_id,start_id,setting_id,session_id,status,
                    counters_json,times_json,caps_json,final_x_json) VALUES (?,1,?,?,'fixture','success','{}','{}','{}',?)""",
                    (id,id,tid,missing_point && id==3 ? nothing : snapshot))
            end
            SDFW.SQLite.execute(db,"""INSERT INTO runs(run_id,instance_id,start_id,setting_id,session_id,status,
                counters_json,times_json,caps_json) VALUES (4,1,1,2,'fixture','fail_time','{}','{}','{}')""")
        finally
            SDFW.DBInterface.close!(db)
        end
        p
    end

    function fixture_objectives(p,x;bits=256)
        t=(SDFW.read_exact(x[1])-1)/2
        a=t^2+SDFW.read_exact(x[2])-SDFW.read_exact(p.lower[2]);b=1-t
        [(BigFloat(a),BigFloat(a)),(BigFloat(b),BigFloat(b))]
    end

    function fixture_front_solver(counter;stop_after=typemax(Int),hints=nothing)
        function solve(p;weights=(1,0),epsilon=nothing,epsilon_point=nothing,feasible_point=nothing,gap_abs=1e-7,time_limit=30.)
            counter[]+=1
            counter[]>stop_after && error("fixture interruption")
            hints===nothing || push!(hints,(;epsilon,epsilon_point,feasible_point))
            e=epsilon_point===nothing ? epsilon : 1-(SDFW.read_exact(epsilon_point[1])-1)/2
            t=e===nothing ? (weights==(0,1) ? 1//1 : 0//1) : max(0//1,1-SDFW.read_exact(e))
            x=SDFW.read_exact.(p.lower);x[1]=1+2t
            value=weights==(0,1) ? 1-t : t^2
            Dict{String,Any}("status"=>"certified","fixture"=>true,
                "weights"=>SDFW.exact_json.(collect(weights)),"epsilon"=>epsilon===nothing ? nothing : SDFW.exact_json(epsilon),
                "epsilon_point"=>epsilon_point===nothing ? nothing : SDFW.exact_json.(epsilon_point),
                "point"=>SDFW.exact_json.(x),"lower"=>SDFW.exact_json(value),
                "upper"=>SDFW.exact_json(value),"gap"=>SDFW.exact_json(0),
                "objective_bounds"=>[[SDFW.exact_json(lo),SDFW.exact_json(hi)] for (lo,hi) in fixture_objectives(p,x)])
        end
    end
    fixture_front_verifier(p,c)=get(c,"fixture",false) && SDFW.read_exact(c["gap"])==0
    fixture_front_range(p,firstcert,lastcert)=(BigInt(1)//1,BigInt(1)//1)

    @testset "Stored SD identity and all successful original points" begin
        mktempdir() do dir
            path=joinpath(dir,"source.sqlite");front_source_fixture(path)
            before=read(path)
            source=SDFW.load_sd_source(path)
            @test source["problem"].name==:SD
            @test source["source_instance"]["instance_key"]=="stored-sd"
            @test length(source["source_points"])==3
            @test [r["method"] for r in source["source_points"]]==["explicit_n3_spectral","scalarization","explicit_n3_spectral"]
            @test source["source_points"][1]["x"][1]==3//2
            @test read(path)==before
            bad=joinpath(dir,"bad.sqlite");front_source_fixture(bad;missing_point=true)
            @test_throws ArgumentError SDFW.load_sd_source(bad)
        end
    end

    @testset "Certified adaptive grid, exact endpoint excess, and checked resume" begin
        mktempdir() do dir
            path=joinpath(dir,"source.sqlite");front_source_fixture(path)
            output=joinpath(dir,"front");before=read(path);counter=Ref(0)
            kwargs=(target_points=8,max_points=100,solve_fn=fixture_front_solver(counter),
                verify_fn=fixture_front_verifier,objective_fn=fixture_objectives,range_fn=fixture_front_range,io=devnull)
            result=SDFW.build_sd_front(path,output;kwargs...)
            @test result["front_count"]>8
            @test all(<=(1/7+1e-12),result["max_normalized_successive_gaps"])
            @test result["successful_source_points"]==3
            @test result["excess_by_method"]["explicit_n3_spectral"]["count"]==2
            @test result["excess_by_method"]["explicit_n3_spectral"]["absolute_median"]≈.25
            @test result["excess_by_method"]["explicit_n3_spectral"]["absolute_max"]≈.375
            @test result["excess_by_method"]["scalarization"]["absolute_max"]≈.25
            @test result["max_certificate_gap"]==0
            @test result["source_database_sha256_before"]==result["source_database_sha256_after"]==bytes2hex(SDFW.sha256(before))
            @test isfile(joinpath(output,"front.json")) && isfile(joinpath(output,"sd_front.sqlite"))
            @test result["endpoints"][1]["kind"]=="objective_1_minimum"
            @test result["endpoints"][2]["kind"]=="objective_2_minimum"
            calls=counter[]
            @test SDFW.build_sd_front(path,output;kwargs...)["points"]==result["points"]
            @test counter[]==calls
            summary_before=read(joinpath(output,"sd_front.sqlite"))
            summary=SDFW.sd_front_summary(output)
            @test summary["front_count"]==result["front_count"]
            @test all(k->!haskey(summary,k),("points","point_bounds","endpoints","final_point_excess_bounds"))
            @test summary["excess_by_method"]==result["excess_by_method"]
            @test read(joinpath(output,"sd_front.sqlite"))==summary_before
            @test read(path)==before
            @test_throws ArgumentError SDFW.build_sd_front(path,output;kwargs...,gap_abs=1e-8)
            db=SDFW.SQLite.DB(joinpath(output,"sd_front.sqlite"))
            row=SDFW.NR.query_one(db,"SELECT solve_key,certificate_json FROM solves LIMIT 1")
            cert=SDFW.JSON.parse(row["certificate_json"]);cert["fixture"]=false
            SDFW.SQLite.execute(db,"UPDATE solves SET certificate_json=? WHERE solve_key=?",(SDFW.JSON.json(cert),row["solve_key"]))
            SDFW.DBInterface.close!(db)
            @test_throws ArgumentError SDFW.build_sd_front(path,output;kwargs...)
        end
    end

    @testset "Interrupted work is retained and unresolved spacing fails explicitly" begin
        mktempdir() do dir
            path=joinpath(dir,"source.sqlite");front_source_fixture(path)
            output=joinpath(dir,"front");counter=Ref(0)
            @test_throws ErrorException SDFW.build_sd_front(path,output;target_points=8,max_points=100,
                solve_fn=fixture_front_solver(counter;stop_after=2),verify_fn=fixture_front_verifier,objective_fn=fixture_objectives,range_fn=fixture_front_range,io=devnull)
            db=SDFW.NR.readonly_db(joinpath(output,"sd_front.sqlite"))
            @test SDFW.NR.query_one(db,"SELECT count(*) AS n FROM solves")["n"]==2
            SDFW.DBInterface.close!(db)
            partial=SDFW.sd_front_summary(output)
            @test !partial["complete"] && partial["retained_certificates"]==2
            @test partial["configuration"]["target_points"]==8
            count2=Ref(0)
            @test SDFW.build_sd_front(path,output;target_points=8,max_points=100,
                solve_fn=fixture_front_solver(count2),verify_fn=fixture_front_verifier,objective_fn=fixture_objectives,range_fn=fixture_front_range,io=devnull)["front_count"]>8
            @test_throws ErrorException SDFW.build_sd_front(path,joinpath(dir,"capped");target_points=8,max_points=8,
                solve_fn=fixture_front_solver(Ref(0)),verify_fn=fixture_front_verifier,objective_fn=fixture_objectives,range_fn=fixture_front_range,io=devnull)
        end
    end

    @testset "True-front range enclosure controls conservative normalization" begin
        mktempdir() do dir
            path=joinpath(dir,"source.sqlite");front_source_fixture(path)
            calls=Ref(0)
            range=(p,a,b)->begin
                calls[]+=1
                @test SDFW.read_exact.(a["weights"])==[1,0]
                @test SDFW.read_exact.(b["weights"])==[0,1]
                (BigInt(1)//2,BigInt(2)//1)
            end
            result=SDFW.build_sd_front(path,joinpath(dir,"front");target_points=8,max_points=100,
                solve_fn=fixture_front_solver(Ref(0)),verify_fn=fixture_front_verifier,
                objective_fn=fixture_objectives,range_fn=range,io=devnull)
            @test calls[]==1
            @test SDFW.read_exact.(result["reference_f1_range_bounds"])==[1//2,2//1]
            row=result["excess_by_method"]["scalarization"]
            @test SDFW.read_exact.(row["relative_max_bounds"])==[1//8,1//2]
            @test row["relative_max"]==.5
            @test result["max_normalized_successive_gaps"][1]≈2*result["max_successive_gaps"][1]
        end
    end

    @testset "Certificate source identity covers the package implementation" begin
        config=SDFW._front_config(8,100,1e-7,30.)
        hashes=config["source_sha256"]
        @test hashes isa AbstractDict
        if hashes isa AbstractDict
            root=joinpath(@__DIR__,"..")
            files=filter(f->endswith(f,".jl"),readdir(joinpath(root,"src")))
            @test length(hashes)==length(files)+3
            @test all(file->haskey(hashes,"src/"*file),files)
            @test all(file->haskey(hashes,file),("analysis/SDFront.jl","analysis/sd_front_workflow.jl","Manifest.toml"))
            @test hashes["src/euclidean_oracle.jl"]==bytes2hex(SDFW.sha256(read(joinpath(root,"src","euclidean_oracle.jl"))))
        end
    end

    @testset "Fresh JSON publication preserves a source named like the old temporary" begin
        mktempdir() do dir
            path=joinpath(dir,"front.json.tmp");front_source_fixture(path)
            before=read(path)
            result=SDFW.build_sd_front(path,dir;target_points=8,max_points=100,
                solve_fn=fixture_front_solver(Ref(0)),verify_fn=fixture_front_verifier,
                objective_fn=fixture_objectives,range_fn=fixture_front_range,io=devnull)
            @test result["complete"]
            @test isfile(path) && read(path)==before
            if isfile(path)
                @test result["source_database_sha256_after"]==bytes2hex(SDFW.sha256(read(path)))
                db=SDFW.NR.readonly_db(path)
                @test SDFW.NR.query_one(db,"SELECT count(*) AS n FROM runs")["n"]==4
                SDFW.DBInterface.close!(db)
            end
        end
    end

    @testset "Reference caches reject changed identities, requests and certificates before writing" begin
        mktempdir() do dir
            path=joinpath(dir,"source.sqlite");front_source_fixture(path)
            original=joinpath(dir,"original");counter=Ref(0)
            kwargs=(target_points=8,max_points=100,solve_fn=fixture_front_solver(counter),
                verify_fn=fixture_front_verifier,objective_fn=fixture_objectives,range_fn=fixture_front_range,io=devnull)
            SDFW.build_sd_front(path,original;kwargs...)
            source_before=read(path)
            for kind in (:proof,:binding,:key,:request,:signature,:core_hash,:other_hash,:version,:grid,:source)
                output=joinpath(dir,string(kind));mkpath(output)
                cache=joinpath(output,"sd_front.sqlite");cp(joinpath(original,"sd_front.sqlite"),cache)
                db=SDFW.SQLite.DB(cache)
                try
                    row=SDFW.NR.query_one(db,"SELECT * FROM metadata WHERE singleton=1")
                    identity=SDFW.JSON.parse(row["identity_json"]);c=identity["configuration"]
                    kind==:core_hash && (c["source_sha256"]["analysis/SDFront.jl"]="changed")
                    kind==:other_hash && (c["source_sha256"]["src/geometry.jl"]="changed")
                    kind==:version && (c["solver_version"]="1.0.2")
                    kind==:grid && (c["target_points"]=9)
                    kind==:source && (identity["source_inventory"][1]["point"][1]=SDFW.exact_json(13//8))
                    encoded=SDFW._front_canonical(identity);digest=SDFW._front_digest(identity)
                    SDFW.SQLite.execute(db,"UPDATE metadata SET identity_json=?,identity_sha256=? WHERE singleton=1",(encoded,digest))
                    row=SDFW.NR.query_one(db,"SELECT * FROM solves LIMIT 1")
                    if kind in (:proof,:binding)
                        cert=SDFW.JSON.parse(row["certificate_json"])
                        kind==:proof ? (cert["fixture"]=false) : (cert["epsilon"]=SDFW.exact_json(999))
                        SDFW.SQLite.execute(db,"UPDATE solves SET certificate_json=? WHERE solve_key=?",(SDFW.JSON.json(cert),row["solve_key"]))
                    elseif kind==:key
                        SDFW.SQLite.execute(db,"UPDATE solves SET solve_key='changed' WHERE solve_key=?",(row["solve_key"],))
                    elseif kind==:request
                        SDFW.SQLite.execute(db,"UPDATE solves SET request_json=? WHERE solve_key=?",(" "*row["request_json"],row["solve_key"]))
                    elseif kind==:signature
                        SDFW.SQLite.execute(db,"UPDATE metadata SET identity_sha256='changed' WHERE singleton=1")
                    end
                finally
                    SDFW.DBInterface.close!(db)
                end
                before=read(cache);calls=counter[]
                @test_throws ArgumentError SDFW.build_sd_front(path,output;kwargs...)
                @test read(cache)==before && read(path)==source_before
                @test counter[]==calls
            end
        end
    end

    @testset "Grid and source-point hints preserve scientific requests and keys" begin
        mktempdir() do dir
            path=joinpath(dir,"source.sqlite");front_source_fixture(path)
            output=joinpath(dir,"front");hints=NamedTuple[]
            result=SDFW.build_sd_front(path,output;target_points=8,max_points=100,
                solve_fn=fixture_front_solver(Ref(0);hints),verify_fn=fixture_front_verifier,
                objective_fn=fixture_objectives,range_fn=fixture_front_range,io=devnull)
            expected=SDFW.read_exact.(result["endpoints"][2]["certificate"]["point"])
            grid=filter(h->h.epsilon!==nothing,hints)
            @test !isempty(grid)
            @test all(h->h.feasible_point==expected,grid)
            @test all(h->h.feasible_point===nothing,filter(h->h.epsilon===nothing && h.epsilon_point===nothing,hints))
            sources=filter(h->h.epsilon_point!==nothing,hints)
            @test length(sources)==3
            @test all(h->h.feasible_point==expected,sources)
            @test [h.epsilon_point for h in sources]==[p["x"] for p in SDFW.load_sd_source(path)["source_points"]]
            db=SDFW.NR.readonly_db(joinpath(output,"sd_front.sqlite"))
            rows=SDFW.NR.query_rows(db,"SELECT solve_key,request_json FROM solves")
            @test all(r->Set(keys(SDFW.JSON.parse(r["request_json"])))==Set(("weights","epsilon","epsilon_point")),rows)
            @test all(r->r["solve_key"]==SDFW._front_digest(SDFW.JSON.parse(r["request_json"])),rows)
            SDFW.DBInterface.close!(db)
        end
    end

    @testset "Hard-linked output aliases are rejected before any write" begin
        for filename in ("sd_front.sqlite","front.json")
            mktempdir() do dir
                path=joinpath(dir,"source.sqlite");front_source_fixture(path)
                output=joinpath(dir,"front");mkpath(output)
                destination=joinpath(output,filename)
                available=try
                    hardlink(path,destination)
                    true
                catch err
                    err isa Base.IOError || err isa SystemError || rethrow()
                    false
                end
                if available
                    @test samefile(path,destination)
                    before=read(path)
                    @test_throws ArgumentError SDFW.build_sd_front(path,output;target_points=8,max_points=100,
                        solve_fn=fixture_front_solver(Ref(0)),verify_fn=fixture_front_verifier,
                        objective_fn=fixture_objectives,range_fn=fixture_front_range,io=devnull)
                    @test read(path)==before
                    @test read(destination)==before
                else
                    @test_skip false
                end
            end
        end
    end

    @testset "Strict reference-front CLI" begin
        @test SDFW.sd_front_args(["--help"])===nothing
        @test SDFW.sd_front_args(["--summary","--output=front"])["summary"]
        @test SDFW.sd_front_args(["--database=source.sqlite","--output=front"])["target_points"]==1000
        for args in (String[],["--database=a"],["--output=b"],["--database=a","--output=b","--force"],
                ["--database=a","--database=b","--output=c"],["--database=a","--output=b","--target-points=1"],
                ["--database=a","--output=b","--gap-abs=NaN"],["--summary","--output=b","--target-points=20"])
            @test_throws ArgumentError SDFW.sd_front_args(args)
        end
    end
end
