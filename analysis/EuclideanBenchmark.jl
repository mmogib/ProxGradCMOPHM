module EuclideanBenchmark
using ProxGradCMOPHM, Dates, JSON, SHA, Printf
import ProxGradCMOPHM as PG
include("NumericsResults.jl")
const NR=NumericsResults
const RUNNER_VERSION="1.0.0"
const PROBLEMS=(:JOS1,:FDS,:SD)
const CAPS=Dict("time_limit"=>120.,"inner_time_limit"=>30.,"maxiter"=>2000,
    "maxcalls"=>10000,"max_reductions"=>60,"tolerance"=>1e-6,"gap_abs"=>1e-7,"gap_rel"=>0.01)
const UTC_NOW=()->string(Dates.now(Dates.UTC))

"""Declared front-construction weights; every boundary weight is retained."""
function scalarization_weights(name)
    name=Symbol(uppercase(string(name)))
    name in (:JOS1,:SD) && return [[j/99,1-j/99] for j in 0:99]
    name==:FDS && return [[i/13,j/13,(13-i-j)/13] for i in 0:13 for j in 0:13-i]
    throw(ArgumentError("unknown Euclidean problem: $name"))
end

run_args(args)=NR.results_args(args,("database",))
blob(data)=Vector{UInt8}(codeunits(JSON.json(data)))
unblob(data)=JSON.parse(String(data))
metric(result,key,default=nothing)=get(result.metrics,key,default)
function exact_snapshot(value)
    value isa Real && isfinite(value) || return nothing
    q=PG._exact_rational(value)
    Dict("numerator"=>string(numerator(q)),"denominator"=>string(denominator(q)))
end
function mapstrings(data)
    data isa AbstractDict && return Dict{String,Any}(string(k)=>mapstrings(v) for (k,v) in data)
    data isa NamedTuple && return Dict{String,Any}(string(k)=>mapstrings(v) for (k,v) in pairs(data))
    data isa Tuple && return map(mapstrings,collect(data))
    data isa AbstractVector && return map(mapstrings,data)
    data isa Symbol && return string(data)
    data isa Real && return isfinite(data) ? data : nothing
    data
end

function store_instance!(db,key,name,data,starts)
    NR.transaction(db) do
        row=NR.query_one(db,"SELECT * FROM instances WHERE problem='P1' AND instance_key=?",(key,))
        if row===nothing
            params=Dict("name"=>string(name),"n"=>length(first(starts)),"m"=>(name==:FDS ? 3 : 2),
                "method_starts"=>length(starts),"runner_version"=>RUNNER_VERSION)
            NR.SQLite.execute(db,"INSERT INTO instances(problem,instance_key,block,parameters_json,data) VALUES ('P1',?,?,?,?)",
                (key,lowercase(string(name)),JSON.json(params),blob(data)))
            row=NR.query_one(db,"SELECT * FROM instances WHERE problem='P1' AND instance_key=?",(key,))
        else
            row["block"]==lowercase(string(name)) && unblob(row["data"])==mapstrings(data) ||
                throw(ArgumentError("stored instance differs: $key"))
        end
        iid=row["instance_id"]
        ids=[store_start!(db,iid,string(j),j,x) for (j,x) in enumerate(starts)]
        (instance_id=iid,start_ids=ids)
    end
end

function store_start!(db,iid,key,logical,x)
    row=NR.query_one(db,"SELECT start_id,x0,source_start_id FROM starts WHERE instance_id=? AND start_key=?",(iid,key))
    if row===nothing
        NR.SQLite.execute(db,"INSERT INTO starts(instance_id,start_key,source_start_id,x0) VALUES (?,?,?,?)",(iid,key,logical,blob(x)))
        return NR.query_one(db,"SELECT last_insert_rowid() AS id")["id"]
    end
    row["source_start_id"]==logical && unblob(row["x0"])==x || throw(ArgumentError("stored start differs: $key"))
    row["start_id"]
end

function store_setting!(db,setting; weights=nothing)
    id=string(setting.id); method=string(setting.method)
    control=string(setting.control); rule=string(setting.beta_rule)
    params=mapstrings(setting)
    weights!==nothing && (params["weights"]=weights;params["stopping"]="scalar beta-one criticality; front construction")
    row=NR.query_one(db,"SELECT * FROM settings WHERE setting_key=?",(id,))
    if row===nothing
        NR.SQLite.execute(db,"""INSERT INTO settings(setting_key,method,control,beta_rule,initialization,parameters_json)
            VALUES (?,?,?,?,'G0',?)""",(id,method,control,rule,JSON.json(params)))
        return NR.query_one(db,"SELECT last_insert_rowid() AS id")["id"]
    end
    (row["method"],row["control"],row["beta_rule"],row["initialization"])==(method,control,rule,"G0") ||
        throw(ArgumentError("stored setting has different semantics: $id"))
    weights!==nothing && get(JSON.parse(row["parameters_json"]),"weights",nothing)!=weights &&
        throw(ArgumentError("stored scalarization weights differ: $id"))
    row["setting_id"]
end

function start_session!(db;metadata=Dict())
    id="euclidean-"*Dates.format(Dates.now(Dates.UTC),"yyyymmddTHHMMss")*"-"*string(time_ns())
    NR.SQLite.execute(db,"INSERT INTO sessions VALUES (?,'euclidean',?,?,NULL)",(id,JSON.json(mapstrings(metadata)),UTC_NOW()))
    id
end
end_session!(db,id)=NR.SQLite.execute(db,"UPDATE sessions SET ended_at=? WHERE session_id=?",(UTC_NOW(),id))
completed(db,iid,sid,tid)=NR.query_one(db,"SELECT run_id FROM runs WHERE instance_id=? AND start_id=? AND setting_id=?",(iid,sid,tid))!==nothing

function store_run!(db,iid,sid,tid,session,result;final_f=nothing,front_seconds=0.,
        final_f_reason="no finite final original-objective vector",after_insert=(db,id)->nothing)
    counters=mapstrings(metric(result,:counters,Dict()))
    counters["outcome_reason"]=string(metric(result,:reason,result.flag))
    times=mapstrings(metric(result,:times,Dict()))
    times["front_evaluation_seconds"]=front_seconds
    times["front_evaluation_in_primary"]=false
    lower=metric(result,:final_crit_lower); upper=metric(result,:final_crit_upper)
    lo=NR.float_bound(lower,false);hi=NR.float_bound(upper,true)
    source=metric(result,:final_crit_source)
    interval=lo===nothing || hi===nothing ? nothing : JSON.json(Dict("criticality_lower"=>exact_snapshot(lower),
        "criticality_upper"=>exact_snapshot(upper),"source"=>source,"iterate"=>result.iterations,
        "native_beta"=>exact_snapshot(metric(result,:final_crit_beta))))
    normvalue=metric(result,:final_vnorm)
    point=all(isfinite,result.x) ? JSON.json(exact_snapshot.(result.x)) : nothing
    values=(iid,sid,tid,session,string(result.flag),result.iterations,get(counters,"model_solves",get(counters,"model_calls",nothing)),
        metric(result,:primary_seconds,result.cpu_time),metric(result,:inclusive_seconds,result.cpu_time),metric(result,:process_cpu_seconds),
        JSON.json(counters),JSON.json(times),JSON.json(merge(CAPS,mapstrings(metric(result,:caps,Dict())))),lo,hi,interval,
        source===nothing ? nothing : string(source),lo===nothing ? metric(result,:final_crit_reason,"no current final-point certificate") : nothing,
        normvalue,normvalue===nothing ? nothing : result.iterations,normvalue===nothing ? "no current native direction" : nothing,
        metric(result,:last_native_vnorm),metric(result,:last_native_iterate),final_f===nothing ? nothing : JSON.json(mapstrings(final_f)),
        final_f===nothing ? final_f_reason : nothing,UTC_NOW(),point)
    NR.transaction(db) do
        NR.SQLite.execute(db,"""INSERT INTO runs(instance_id,start_id,setting_id,session_id,status,iterations,model_solves,
            primary_seconds,inclusive_seconds,process_cpu_seconds,counters_json,times_json,caps_json,final_crit_lower,final_crit_upper,
            final_interval_json,final_crit_source,final_crit_reason,final_vnorm,final_vnorm_iterate,final_vnorm_reason,
            last_native_vnorm,last_native_iterate,final_f_json,final_f_reason,committed_at,final_x_json)
            VALUES ($(join(fill("?",length(values)),",")))""",values)
        id=NR.query_one(db,"SELECT last_insert_rowid() AS id")["id"]
        after_insert(db,id)
        id
    end
end

function stored_case!(db,name)
    key="euclidean-$(lowercase(string(name)))-v1"
    row=NR.query_one(db,"SELECT * FROM instances WHERE problem='P1' AND instance_key=?",(key,))
    if row===nothing
        problem=PG.euclidean_instance(name)
        starts=PG.euclidean_starts(problem)
        coords=store_instance!(db,key,name,PG.euclidean_data(problem),starts)
    else
        problem=PG.euclidean_from_data(unblob(row["data"]))
        rows=NR.query_rows(db,"SELECT * FROM starts WHERE instance_id=? AND source_start_id<=100 ORDER BY source_start_id",(row["instance_id"],))
        length(rows)==100 && [r["source_start_id"] for r in rows]==collect(1:100) || throw(ArgumentError("incomplete shared starts for $name"))
        starts=[Float64.(unblob(r["x0"])) for r in rows]
        coords=(instance_id=row["instance_id"],start_ids=[r["start_id"] for r in rows])
    end
    problem,starts,coords
end

function warmup!(settings;io=stdout)
    println(io,"Unmeasured compilation warm-up on a two-variable fixture.")
    problem=PG.euclidean_warmup_problem()
    for setting in settings
        PG.solve_euclidean(problem,[0.4,0.7];setting,maxiter=1,track=false)
    end
    println(io,"Compilation warm-up complete.")
    flush(io)
end

function environment_metadata(settings)
    manifest=joinpath(@__DIR__,"..","Manifest.toml")
    sources=[joinpath(@__DIR__,"..","src","euclidean_$(part).jl") for part in ("problem","oracle","methods")]
    root=dirname(@__DIR__)
    commit=try readchomp(`git -c safe.directory=$root -C $root rev-parse HEAD`) catch; nothing end
    Dict("runner_version"=>RUNNER_VERSION,"julia"=>string(VERSION),"threads"=>Threads.nthreads(),
        "cpu"=>Sys.CPU_NAME,"os"=>string(Sys.KERNEL),"blas_threads"=>PG.BLAS.get_num_threads(),
        "manifest_sha256"=>bytes2hex(sha256(read(manifest))),
        "method_version"=>PG.EUCLIDEAN_METHOD_VERSION,"method_defaults"=>mapstrings(PG.EUCLIDEAN_METHOD_DEFAULTS),
        "core_defaults"=>mapstrings(PG.P2_DEFAULTS),"comparator_defaults"=>mapstrings(PG.COMPARATOR_DEFAULTS),
        "source_sha256"=>bytes2hex(sha256(reduce(vcat,read.(sources)))),
        "commit"=>commit,
        "settings"=>mapstrings(settings),"caps"=>CAPS,"timing"=>"one measured call; assessment excluded from primary",
        "front_evaluation"=>"original F at final point, outside algorithm caps and primary/inclusive solver clocks",
        "scalarization_stopping"=>"scalar beta-one model; distinct from multiobjective stopping")
end

function measure_solve(solve_fn,problem,x0;setting,cpu_clock=PG._experiment_cpu_seconds)
    cpu0=cpu_clock()
    result=solve_fn(problem,copy(x0);setting,track=false)
    result.metrics[:process_cpu_seconds]=max(0.,cpu_clock()-cpu0)
    result
end

"""Run the full fixed panel, retaining one transaction per terminal observation."""
function run_euclidean(database;io=stdout,solve_fn=PG.solve_euclidean,warmup_fn=warmup!)
    Threads.nthreads()==1 || throw(ArgumentError("use julia --threads=1 for this benchmark"))
    PG.BLAS.set_num_threads(1)
    db=NR.open_results(database)
    session=nothing;started=time();completed_now=0;skipped=0
    try
        settings=PG.euclidean_settings()
        tids=Dict(s.id=>store_setting!(db,s) for s in settings)
        cases=[stored_case!(db,name) for name in PROBLEMS]
        checks=[PG.euclidean_front_check(case[1]) for case in cases]
        for (name,check) in zip(PROBLEMS,checks)
            println(io,"$name data-only front check: ",JSON.json(mapstrings(check)))
        end
        all(check->check.passed,checks) || throw(ArgumentError("data-only noncollapse check was inconclusive; inspect stored data before running"))
        metadata=environment_metadata(settings);metadata["front_checks"]=mapstrings(checks)
        session=start_session!(db;metadata)
        work=NamedTuple[]
        for (name,(problem,starts,coords)) in zip(PROBLEMS,cases)
            # Rotate method ordering across starts; common starts and all terminal rows remain fixed.
            for j in eachindex(starts), offset in 0:length(settings)-1
                setting=settings[mod1(j+offset,length(settings))]
                push!(work,(;name,problem,original=problem,x0=starts[j],iid=coords.instance_id,sid=coords.start_ids[j],
                    tid=tids[setting.id],setting,start=j,scalar=false))
            end
            weights=scalarization_weights(name)
            scalarstarts=PG.euclidean_starts(problem;count=length(weights),seed=3000+findfirst(==(name),PROBLEMS))
            for (j,w) in enumerate(weights)
                id="scalarization:$(lowercase(string(name))):$j"
                storedsetting=(;id,method=:scalarization,control=:N0,beta_rule=:fixed)
                tid=store_setting!(db,storedsetting;weights=w)
                # Reuse exact stored scalar starts on resume; independently seeded from method starts.
                previous=NR.query_one(db,"SELECT start_id,x0 FROM starts WHERE instance_id=? AND start_key=?",(coords.instance_id,"weight:$j"))
                x0=previous===nothing ? scalarstarts[j] : Float64.(unblob(previous["x0"]))
                sid=store_start!(db,coords.instance_id,"weight:$j",100+j,x0)
                scalar=PG.euclidean_scalarization(problem,w)
                setting=first(settings) # Algorithm 1, N0, beta=1 on the scalar objective.
                push!(work,(;name,problem=scalar,original=problem,x0,iid=coords.instance_id,sid,tid,setting,start=j,scalar=true))
            end
        end
        pending=count(item->!completed(db,item.iid,item.sid,item.tid),work)
        println(io,"$pending measured calls pending; $(length(work)-pending) already committed. Total panel: $(length(work)).")
        flush(io)
        pending>0 && warmup_fn(settings;io)
        for (ordinal,item) in enumerate(work)
            if completed(db,item.iid,item.sid,item.tid)
                skipped+=1;continue
            end
            result=measure_solve(solve_fn,item.problem,item.x0;setting=item.setting)
            front_started=time()
            final_f=if all(isfinite,result.x)
                try
                    bounds=PG.euclidean_bounds(item.original,result.x;bits=128)
                    f=[Float64((sum(fb)+sum(gb))/2) for (fb,gb) in zip(bounds.smooth,bounds.support)]
                    all(isfinite,f) ? Float64.(f) : nothing
                catch err
                    err isa InterruptException && rethrow()
                    nothing
                end
            else
                nothing
            end
            front_seconds=time()-front_started
            store_run!(db,item.iid,item.sid,item.tid,session,result;final_f,front_seconds)
            completed_now+=1
            label=item.scalar ? "scalarization" : item.setting.id
            @printf(io,"[%d/%d] %s start=%d %s status=%s primary_s=%.6g\n",ordinal,length(work),string(item.name),
                item.start,label,string(result.flag),metric(result,:primary_seconds,result.cpu_time))
            flush(io)
        end
        counts=NR.query_rows(db,"""SELECT block,status,count(*) AS n FROM runs JOIN instances USING(instance_id)
            WHERE problem='P1' GROUP BY block,status ORDER BY block,status""")
        summary=Dict("completed"=>completed_now,"skipped"=>skipped,"elapsed_seconds"=>time()-started,"outcomes"=>counts)
        println(io,JSON.json(summary));flush(io)
        summary
    finally
        session!==nothing && end_session!(db,session)
        # The backup command operates only after this handle and WAL are closed.
        NR.SQLite.execute(db,"PRAGMA wal_checkpoint(TRUNCATE)")
        NR.DBInterface.close!(db)
    end
end
end
