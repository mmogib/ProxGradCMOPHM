# This file is included inside SDFront. The benchmark source is always read-only.
const WORKFLOW_VERSION="1.0.3"
function _front_canonical(x)
    x isa AbstractDict && return "{"*join([JSON.json(string(k))*":"*_front_canonical(x[k]) for k in sort!(collect(keys(x));by=string)],",")*"}"
    x isa Union{AbstractVector,Tuple} && return "["*join(_front_canonical.(collect(x)),",")*"]"
    JSON.json(x)
end
_front_digest(x)=bytes2hex(sha256(_front_canonical(x)))
_front_file_sha256(path)=open(stream->bytes2hex(sha256(stream)),path,"r")
_front_float(x)=let v=Float64(x)
    isfinite(v) || throw(ArgumentError("reference output is outside finite plotting range"))
    v
end

"""Read the stored original SD instance and retain every successful endpoint."""
function load_sd_source(database)
    db=NR.readonly_db(database)
    try
        instances=NR.query_rows(db,"SELECT instance_id,problem,instance_key,block,data FROM instances WHERE problem='P1' AND lower(block)='sd' ORDER BY instance_id")
        length(instances)==1 || throw(ArgumentError("expected exactly one stored original SD instance"))
        row=only(instances)
        row["data"]===nothing && throw(ArgumentError("stored SD input data are missing"))
        bytes=Vector{UInt8}(row["data"])
        p=PG.euclidean_from_data(JSON.parse(String(copy(bytes))))
        validate_problem(p)
        identity=Dict{String,Any}(k=>row[k] for k in ("instance_id","problem","instance_key","block"))
        identity["data_sha256"]=bytes2hex(sha256(bytes))
        rows=NR.query_rows(db,"""SELECT r.run_id,r.status,r.final_x_json,t.setting_key,t.method AS stored_method
            FROM runs r JOIN settings t USING(setting_id)
            WHERE r.instance_id=? AND r.status='success' ORDER BY r.run_id""",(row["instance_id"],))
        isempty(rows) && throw(ArgumentError("stored SD has no successful final points"))
        points=Dict{String,Any}[];inventory=Dict{String,Any}[]
        for r in rows
            r["final_x_json"]===nothing && throw(ArgumentError("successful SD run $(r["run_id"]) has no original final point"))
            snapshot=JSON.parse(r["final_x_json"])
            x=try read_exact.(snapshot) catch
                throw(ArgumentError("invalid exact final point for SD run $(r["run_id"])"))
            end
            length(x)==length(p.lower) && all(read_exact.(p.lower) .<= x .<= read_exact.(p.upper)) ||
                throw(ArgumentError("SD run $(r["run_id"]) has an invalid original final point"))
            method=r["stored_method"]=="scalarization" ? "scalarization" : r["setting_key"]
            entry=Dict{String,Any}("run_id"=>r["run_id"],"method"=>method,"setting_key"=>r["setting_key"],"x"=>x)
            push!(points,entry)
            push!(inventory,Dict("run_id"=>r["run_id"],"status"=>r["status"],"setting_key"=>r["setting_key"],
                "stored_method"=>r["stored_method"],"point"=>exact_json.(x)))
        end
        Dict{String,Any}("problem"=>p,"source_instance"=>identity,"source_points"=>points,
            "source_inventory"=>inventory,"source_inventory_sha256"=>_front_digest(inventory))
    finally
        DBInterface.close!(db)
    end
end

function _front_config(target_points,max_points,gap_abs,time_limit)
    target_points isa Integer && target_points>=3 || throw(ArgumentError("target_points must be at least three"))
    max_points isa Integer && max_points>=target_points || throw(ArgumentError("max_points must be at least target_points"))
    gap_abs isa Real && isfinite(gap_abs) && 0<gap_abs<=1e-7 || throw(ArgumentError("gap_abs must be positive and at most 1e-7"))
    time_limit isa Real && isfinite(time_limit) && time_limit>0 || throw(ArgumentError("time_limit must be positive and finite"))
    root=dirname(@__DIR__)
    files=vcat([joinpath(@__DIR__,"SDFront.jl"),@__FILE__,joinpath(root,"Manifest.toml")],
        sort!(filter(f->endswith(f,".jl"),readdir(joinpath(root,"src");join=true))))
    Dict("workflow_version"=>WORKFLOW_VERSION,"solver_version"=>VERSION,
        "target_points"=>target_points,"max_points"=>max_points,"gap_abs"=>exact_json(gap_abs),
        "time_limit"=>exact_json(time_limit),"source_sha256"=>Dict(replace(relpath(f,root),'\\'=>'/')=>bytes2hex(sha256(read(f))) for f in files),
        "grid"=>"epsilon grid; refine until both normalized objective spacings are <= 1/(target_points-1)")
end

function _front_audit_saved_requests(db,problem,gap_abs,verify_fn)
    rows=NR.query_rows(db,"SELECT * FROM solves ORDER BY solve_key")
    for row in rows
        valid=try
            request=JSON.parse(row["request_json"])
            Set(keys(request))==Set(("weights","epsilon","epsilon_point")) || error("request fields differ")
            weights=Tuple(read_exact.(request["weights"]))
            epsilon=request["epsilon"]===nothing ? nothing : read_exact(request["epsilon"])
            ep=request["epsilon_point"]===nothing ? nothing : read_exact.(request["epsilon_point"])
            length(weights)==2 && all(>=(0),weights) && sum(weights)>0 || error("invalid weights")
            epsilon===nothing || ep===nothing || error("ambiguous epsilon request")
            (epsilon===nothing && ep===nothing) || weights==(1,0) || error("invalid epsilon weights")
            canonical=_front_canonical(_front_request(;weights,epsilon,epsilon_point=ep))
            canonical==row["request_json"] && _front_digest(request)==row["solve_key"] &&
                _front_valid(problem,JSON.parse(row["certificate_json"]),request,gap_abs,verify_fn)
        catch err
            err isa InterruptException && rethrow()
            false
        end
        valid || throw(ArgumentError("reference cache request or certificate failed current verification: $(row["solve_key"])"))
    end
    rows
end

"""Open only a cache bound to the exact current source, inputs and configuration."""
function _front_store(path,identity;problem=nothing,verify_fn=verify_certificate)
    encoded=_front_canonical(identity);digest=_front_digest(identity)
    if isfile(path)
        old=NR.readonly_db(path)
        try
            row=NR.query_one(old,"SELECT identity_json,identity_sha256 FROM metadata WHERE singleton=1")
            row!==nothing && row["identity_sha256"]==digest && row["identity_json"]==encoded ||
                throw(ArgumentError("reference cache identity differs from the stored source or requested configuration"))
            problem===nothing || _front_audit_saved_requests(old,problem,read_exact(identity["configuration"]["gap_abs"]),verify_fn)
        finally
            DBInterface.close!(old)
        end
    end
    db=SQLite.DB(path)
    try
        SQLite.execute(db,"PRAGMA busy_timeout=5000")
        SQLite.execute(db,"PRAGMA synchronous=FULL")
        NR.transaction(db) do
            SQLite.execute(db,"CREATE TABLE IF NOT EXISTS metadata(singleton INTEGER PRIMARY KEY CHECK(singleton=1),identity_json TEXT NOT NULL,identity_sha256 TEXT NOT NULL)")
            SQLite.execute(db,"CREATE TABLE IF NOT EXISTS solves(solve_key TEXT PRIMARY KEY,request_json TEXT NOT NULL,certificate_json TEXT NOT NULL,committed_at TEXT NOT NULL)")
            SQLite.execute(db,"CREATE TABLE IF NOT EXISTS failures(attempt_id INTEGER PRIMARY KEY,solve_key TEXT NOT NULL,request_json TEXT NOT NULL,reason TEXT NOT NULL,committed_at TEXT NOT NULL)")
            SQLite.execute(db,"INSERT OR IGNORE INTO metadata VALUES (1,?,?)",(encoded,digest))
        end
        db
    catch
        DBInterface.close!(db)
        rethrow()
    end
end

function _front_request(;weights=(1,0),epsilon=nothing,epsilon_point=nothing)
    Dict("weights"=>exact_json.(collect(weights)),"epsilon"=>epsilon===nothing ? nothing : exact_json(epsilon),
        "epsilon_point"=>epsilon_point===nothing ? nothing : exact_json.(epsilon_point))
end

function _front_valid(p,cert,request,gap_abs,verify_fn)
    try
        get(cert,"status",nothing)=="certified" &&
            all(k->get(cert,k,:missing)==request[k],("weights","epsilon","epsilon_point")) &&
            0<=read_exact(cert["gap"])<=read_exact(gap_abs) && verify_fn(p,cert)
    catch err
        err isa InterruptException && rethrow()
        false
    end
end

function _front_solve!(db,p;weights=(1,0),epsilon=nothing,epsilon_point=nothing,feasible_point=nothing,
        gap_abs,time_limit,solve_fn,verify_fn,io)
    request=_front_request(;weights,epsilon,epsilon_point)
    encoded=_front_canonical(request);key=_front_digest(request)
    row=NR.query_one(db,"SELECT request_json,certificate_json FROM solves WHERE solve_key=?",(key,))
    if row!==nothing
        row["request_json"]==encoded || throw(ArgumentError("reference solve request identity is corrupt"))
        cert=JSON.parse(row["certificate_json"])
        _front_valid(p,cert,request,gap_abs,verify_fn) || throw(ArgumentError("cached reference certificate failed verification: $key"))
        return cert
    end
    cert=try
        value=feasible_point===nothing ? solve_fn(p;weights,epsilon,epsilon_point,gap_abs,time_limit) :
            solve_fn(p;weights,epsilon,epsilon_point,feasible_point,gap_abs,time_limit)
        _front_valid(p,value,request,gap_abs,verify_fn) || error("reference solve has no verified certificate: $key")
        value
    catch err
        # Each earlier successful solve has already committed. Interrupts remain resumable.
        if !(err isa InterruptException)
            NR.transaction(db) do
                SQLite.execute(db,"INSERT INTO failures(solve_key,request_json,reason,committed_at) VALUES (?,?,?,?)",
                    (key,encoded,sprint(showerror,err),string(Dates.now(Dates.UTC))))
            end
        end
        rethrow()
    end
    NR.transaction(db) do
        SQLite.execute(db,"INSERT INTO solves VALUES (?,?,?,?)",(key,encoded,JSON.json(cert),string(Dates.now(Dates.UTC))))
    end
    cert
end

function _front_bounds(cert)
    b=[(read_exact(q[1]),read_exact(q[2])) for q in cert["objective_bounds"]]
    length(b)==2 && all(q->q[1]<=q[2],b) || throw(ArgumentError("invalid certified objective bounds"))
    b
end
_front_sample(cert,epsilon,kind)=Dict{String,Any}("certificate"=>cert,"epsilon"=>epsilon,"kind"=>kind,"bounds"=>_front_bounds(cert))

function _front_unique(samples)
    result=Dict{String,Any}[]
    seen=Set{String}()
    for s in sort(samples;by=s->s["epsilon"])
        key=_front_canonical(s["certificate"]["point"])
        key in seen && continue
        push!(seen,key);push!(result,s)
    end
    result
end

function _front_spacings(samples,ranges)
    gaps=[maximum((max(abs(b["bounds"][j][1]-a["bounds"][j][2]),
        abs(b["bounds"][j][2]-a["bounds"][j][1])) for (a,b) in zip(samples[1:end-1],samples[2:end]));init=0//1) for j=1:2]
    gaps,[gaps[j]/ranges[j] for j=1:2]
end

function _front_excess(p,source_points,solve,objective_fn,range_bounds;io,feasible_point=nothing)
    grouped=Dict{String,Vector{Tuple{Rational{BigInt},Rational{BigInt}}}}()
    entries=Dict{String,Any}[]
    for (i,r) in enumerate(source_points)
        cert=solve(;epsilon_point=r["x"],feasible_point)
        f=objective_fn(p,r["x"])[1]
        lo=max(0//1,read_exact(f[1])-read_exact(cert["upper"]))
        hi=max(0//1,read_exact(f[2])-read_exact(cert["lower"]))
        lo<=hi || error("inconsistent certified final-point excess")
        push!(get!(grouped,r["method"],Tuple{Rational{BigInt},Rational{BigInt}}[]),(lo,hi))
        push!(entries,Dict("run_id"=>r["run_id"],"method"=>r["method"],"absolute_bounds"=>exact_json.([lo,hi]),
            "relative_bounds"=>exact_json.([lo/range_bounds[2],hi/range_bounds[1]])))
        if i%100==0 || i==length(source_points)
            println(io,"Final-point certificates: $i/$(length(source_points))");flush(io)
        end
    end
    summary=Dict{String,Any}()
    for (method,values) in grouped
        lower=first.(values);upper=last.(values)
        median_bounds=[median(lower),median(upper)];max_bounds=[maximum(lower),maximum(upper)]
        relative_median=[median_bounds[1]/range_bounds[2],median_bounds[2]/range_bounds[1]]
        relative_max=[max_bounds[1]/range_bounds[2],max_bounds[2]/range_bounds[1]]
        summary[method]=Dict("count"=>length(values),"absolute_median"=>_front_float(median_bounds[2]),
            "absolute_max"=>_front_float(max_bounds[2]),"relative_median"=>_front_float(relative_median[2]),
            "relative_max"=>_front_float(relative_max[2]),"absolute_median_bounds"=>exact_json.(median_bounds),
            "absolute_max_bounds"=>exact_json.(max_bounds),"relative_median_bounds"=>exact_json.(relative_median),
            "relative_max_bounds"=>exact_json.(relative_max))
    end
    summary,entries
end

"""Compute a separately stored certified reference front and exact final-point excesses.

The injected functions support bounded storage/protocol tests. Normal calls always use
the independently verified original-data solver and objective enclosures.
"""
function build_sd_front(database,output;target_points=1000,max_points=10000,gap_abs=1e-7,time_limit=30.,
        solve_fn=solve_sd,verify_fn=verify_certificate,objective_fn=objective_bounds,range_fn=front_range_bounds,io=stdout)
    config=_front_config(target_points,max_points,gap_abs,time_limit)
    source_before=_front_file_sha256(database)
    source=load_sd_source(database);p=source["problem"]
    output=abspath(output);cache=joinpath(output,"sd_front.sqlite");jsonpath=joinpath(output,"front.json")
    for destination in (cache,jsonpath)
        (abspath(database)==destination || (isfile(destination) && samefile(database,destination))) &&
            throw(ArgumentError("reference output must differ from the source database"))
    end
    mkpath(output)
    identity=Dict("source_instance"=>source["source_instance"],"source_inventory"=>source["source_inventory"],
        "source_inventory_sha256"=>source["source_inventory_sha256"],"configuration"=>config)
    db=_front_store(cache,identity;problem=p,verify_fn)
    try
        solve=(;kwargs...)->_front_solve!(db,p;gap_abs,time_limit,solve_fn,verify_fn,io,kwargs...)
        firstcert=solve(;weights=(1,0));lastcert=solve(;weights=(0,1))
        feasible_point=read_exact.(lastcert["point"])
        firstbounds=_front_bounds(firstcert);lastbounds=_front_bounds(lastcert)
        range1=Tuple(read_exact.(range_fn(p,firstcert,lastcert)))
        range2=firstbounds[2][1]-lastbounds[2][2]
        length(range1)==2 && 0<range1[1]<=range1[2] && range2>0 ||
            error("certified SD endpoints do not resolve a positive objective range")
        ranges=[range1[1],range2]
        emin=lastbounds[2][2];emax=firstbounds[2][2]
        # The F2-minimizing incumbent is strictly feasible at this nearby threshold.
        # Its own certificate remains an objective-2 certificate, never an epsilon/F1 certificate.
        margin=max((emax-emin)/10^10,BigInt(1)//BigInt(2)^100)
        emin+margin<emax || error("cannot place a strictly feasible first epsilon threshold")
        samples=[_front_sample(lastcert,emin,"objective_2_minimum"),_front_sample(firstcert,emax,"objective_1_minimum")]
        for j=0:target_points-3
            e=emin+margin+(emax-emin-margin)*(BigInt(j)//BigInt(target_points-2))
            length(samples)<max_points || error("reference front reached max_points before the initial grid completed")
            push!(samples,_front_sample(solve(;epsilon=e,feasible_point),e,"epsilon_constraint"))
            if (j+1)%100==0
                println(io,"Initial epsilon certificates: $(j+1)/$(target_points-2)");flush(io)
            end
        end
        samples=_front_unique(samples)
        threshold=BigInt(1)//BigInt(target_points-1)
        while true
            gaps,normalized=_front_spacings(samples,ranges)
            all(<=(threshold),normalized) && break
            additions=Dict{String,Any}[]
            for (a,b) in zip(samples[1:end-1],samples[2:end])
                _,localgap=_front_spacings([a,b],ranges)
                all(<=(threshold),localgap) && continue
                length(samples)+length(additions)<max_points || error("reference front reached max_points; requested spacing is unresolved")
                e=(a["epsilon"]+b["epsilon"])/2
                push!(additions,_front_sample(solve(;epsilon=e,feasible_point),e,"epsilon_constraint"))
            end
            updated=_front_unique(vcat(samples,additions))
            length(updated)>length(samples) || error("epsilon refinement produced no new front points; requested spacing is unresolved")
            samples=updated
            println(io,"Adaptive front points: $(length(samples))");flush(io)
        end
        gaps,normalized=_front_spacings(samples,ranges)
        excess,entries=_front_excess(p,source["source_points"],solve,objective_fn,range1;io,feasible_point)
        # Recheck every retained certificate, including cache rows no longer selected by deduplication.
        certrows=NR.query_rows(db,"SELECT request_json,certificate_json FROM solves ORDER BY solve_key")
        maximumgap=0//1
        for row in certrows
            cert=JSON.parse(row["certificate_json"]);request=JSON.parse(row["request_json"])
            _front_valid(p,cert,request,gap_abs,verify_fn) || throw(ArgumentError("retained reference certificate failed final verification"))
            maximumgap=max(maximumgap,read_exact(cert["gap"]))
        end
        endpoints=[Dict("kind"=>kind,"certificate"=>c) for (kind,c) in
            (("objective_1_minimum",firstcert),("objective_2_minimum",lastcert))]
        source_after=_front_file_sha256(database)
        source_before==source_after || error("source database file changed during the reference computation")
        result=Dict{String,Any}("schema_version"=>1,"complete"=>true,"source_instance"=>source["source_instance"],
            "source_database_sha256_before"=>source_before,"source_database_sha256_after"=>source_after,
            "source_inventory_sha256"=>source["source_inventory_sha256"],"identity_sha256"=>_front_digest(identity),
            "configuration"=>config,"points"=>[[_front_float((q[1]+q[2])/2) for q in s["bounds"]] for s in samples],
            "point_bounds"=>[[exact_json.([q[1],q[2]]) for q in s["bounds"]] for s in samples],
            "front_count"=>length(samples),"max_successive_gaps"=>_front_float.(gaps),
            "max_successive_gap_bounds"=>exact_json.(gaps),"max_normalized_successive_gaps"=>_front_float.(normalized),
            "max_certificate_gap"=>_front_float(maximumgap),"max_certificate_gap_exact"=>exact_json(maximumgap),
            "reference_f1_range_bounds"=>exact_json.([range1[1],range1[2]]),"endpoints"=>endpoints,
            "successful_source_points"=>length(source["source_points"]),"excess_by_method"=>excess,
            "final_point_excess_bounds"=>entries,"certificate_count"=>length(certrows),
            "excess_summary_convention"=>"displayed median/max use upper certified bounds; exact lower/upper bounds are retained")
        temporary,stream=mktemp(output)
        try
            JSON.print(stream,result,2);write(stream,'\n')
            close(stream)
            # Same-directory rename replaces an existing report atomically.
            # Without force, a failed rename cannot delete the old destination.
            Base.Filesystem.rename(temporary,jsonpath)
        finally
            isopen(stream) && close(stream)
            isfile(temporary) && rm(temporary)
        end
        println(io,"Certified reference front: $(length(samples)) points; largest certificate gap $(_front_float(maximumgap)).")
        flush(io)
        result
    finally
        DBInterface.close!(db)
    end
end

"""Read completed or interrupted reference storage without opening a writable handle."""
function sd_front_summary(output)
    path=joinpath(abspath(output),"sd_front.sqlite")
    db=NR.readonly_db(path)
    try
        metadata=NR.query_one(db,"SELECT identity_json,identity_sha256 FROM metadata WHERE singleton=1")
        identity=JSON.parse(metadata["identity_json"])
        n=NR.query_one(db,"SELECT count(*) AS n FROM solves")["n"]
        failed=NR.query_one(db,"SELECT count(*) AS n FROM failures")["n"]
        jsonpath=joinpath(abspath(output),"front.json")
        stored=isfile(jsonpath) ? JSON.parsefile(jsonpath) : Dict{String,Any}("complete"=>false,
            "source_instance"=>identity["source_instance"],"source_inventory_sha256"=>identity["source_inventory_sha256"],
            "identity_sha256"=>metadata["identity_sha256"],"configuration"=>identity["configuration"],
            "successful_source_points"=>length(identity["source_inventory"]))
        get(stored,"identity_sha256",metadata["identity_sha256"])==metadata["identity_sha256"] ||
            throw(ArgumentError("front output identity differs from its cache"))
        fields=("complete","source_instance","source_inventory_sha256","identity_sha256",
            "source_database_sha256_before","source_database_sha256_after","configuration","successful_source_points",
            "front_count","max_successive_gaps","max_successive_gap_bounds","max_normalized_successive_gaps",
            "max_certificate_gap","max_certificate_gap_exact","reference_f1_range_bounds","excess_by_method",
            "certificate_count","excess_summary_convention")
        result=Dict{String,Any}(k=>stored[k] for k in fields if haskey(stored,k))
        result["retained_certificates"]=n;result["failed_attempts"]=failed
        result
    finally
        DBInterface.close!(db)
    end
end

function sd_front_args(args)
    args==["--help"] && return nothing
    allowed=Set(("database","output","target-points","max-points","gap-abs","time-limit"))
    options=Dict{String,Any}();summary=false
    for arg in args
        if arg=="--summary"
            summary && throw(ArgumentError("duplicate --summary"));summary=true
        elseif startswith(arg,"--") && occursin('=',arg)
            key,value=split(arg[3:end],'=';limit=2)
            key in allowed && !haskey(options,key) && !isempty(value) || throw(ArgumentError("unknown, duplicate or empty option: $arg"))
            options[key]=value
        else
            throw(ArgumentError("unknown reference-front argument: $arg"))
        end
    end
    haskey(options,"output") || throw(ArgumentError("--output is required"))
    if summary
        all(k->k in ("database","output"),keys(options)) || throw(ArgumentError("--summary accepts only --output and optional --database"))
        return Dict{String,Any}("output"=>options["output"],"summary"=>true)
    end
    haskey(options,"database") || throw(ArgumentError("--database is required"))
    result=Dict{String,Any}("database"=>options["database"],"output"=>options["output"],"summary"=>false)
    for (key,default,T) in (("target-points",1000,Int),("max-points",10000,Int),("gap-abs",1e-7,Float64),("time-limit",30.,Float64))
        value=try haskey(options,key) ? parse(T,options[key]) : default catch
            throw(ArgumentError("invalid --$key"))
        end
        result[replace(key,'-'=>'_')]=value
    end
    _front_config(result["target_points"],result["max_points"],result["gap_abs"],result["time_limit"])
    result
end
