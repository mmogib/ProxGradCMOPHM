module PlaneBenchmark
using ProxGradCMOPHM, Dates, JSON, SHA, Printf
import ProxGradCMOPHM as PG
include("EuclideanBenchmark.jl")
const EB=EuclideanBenchmark
const NR=EB.NR
const RUNNER_VERSION="1.0.0"
const PATTERNS=("DC","DH","DB","CH","CB","HB","DCH","DCB","DHB","CHB")
const LOSSES=(:squared,:cauchy)
run_args(args)=NR.results_args(args,("database",))

case_specs()=[(;pattern,loss,base_id) for loss in LOSSES for pattern in PATTERNS for base_id in 1:3]
case_key(c)="plane-$(lowercase(c.pattern))-$(c.loss)-$(c.base_id)-v1"

"""The fixed scientific work list; eligibility is decided before any solve."""
function work_specs(;cases=case_specs(),diagnostic=true)
    work=NamedTuple[]
    for c in cases, start in 1:5, setting in PG.plane_settings(c.pattern)
        push!(work,(;case=c,key=case_key(c),start,setting,stored_setting=setting,
            diagnostic=false,selection=:negative))
    end
    if diagnostic
        for side in (:negative,:positive), setting in filter(s->s.method==:core &&
                s.beta_rule==:fixed,PG.plane_settings("DC"))
            stored_setting=merge(setting,(id="$(setting.id)_selection_$(side)",))
            push!(work,(;case=nothing,key="plane-two-minimizer-v1",start=1,setting,
                stored_setting,diagnostic=true,selection=side))
        end
    end
    work
end

function ensure_paths!(db)
    NR.SQLite.execute(db,"""CREATE TABLE IF NOT EXISTS paths (
        run_id INTEGER NOT NULL REFERENCES runs ON DELETE CASCADE,
        k INTEGER NOT NULL,point_json TEXT NOT NULL,PRIMARY KEY(run_id,k))""")
end

function store_case!(db,key,p)
    data=EB.mapstrings(PG.plane_data(p));starts=PG.plane_starts(p)
    NR.transaction(db) do
        row=NR.query_one(db,"SELECT * FROM instances WHERE problem='P3' AND instance_key=?",(key,))
        block=p.diagnostic ? "two_minimizer" : "$(lowercase(p.pattern))_$(p.loss)"
        if row===nothing
            params=Dict("pattern"=>p.pattern,"loss"=>string(p.loss),"base_id"=>p.base_id,
                "diagnostic"=>p.diagnostic,"d"=>2,"m"=>length(p.pattern),
                "method_starts"=>length(starts),"runner_version"=>RUNNER_VERSION,
                "projection_checks"=>PG.plane_projection_checks(p))
            NR.SQLite.execute(db,"INSERT INTO instances(problem,instance_key,block,parameters_json,data) VALUES ('P3',?,?,?,?)",
                (key,block,JSON.json(EB.mapstrings(params)),EB.blob(data)))
            row=NR.query_one(db,"SELECT * FROM instances WHERE problem='P3' AND instance_key=?",(key,))
        else
            row["block"]==block && EB.unblob(row["data"])==data ||
                throw(ArgumentError("stored plane data differs: $key"))
        end
        iid=row["instance_id"]
        ids=[EB.store_start!(db,iid,string(j),j,x) for (j,x) in enumerate(starts)]
        (instance_id=iid,start_ids=ids)
    end
end

function stored_case!(db,item)
    row=NR.query_one(db,"SELECT data FROM instances WHERE problem='P3' AND instance_key=?",(item.key,))
    p=if row===nothing
        item.diagnostic ? PG.plane_two_minimizer() :
            PG.plane_instance(item.case.pattern,item.case.loss,item.case.base_id)
    else
        PG.plane_from_data(EB.unblob(row["data"]))
    end
    p,PG.plane_starts(p),store_case!(db,item.key,p)
end

function start_session!(db;metadata=Dict())
    id="plane-"*Dates.format(Dates.now(Dates.UTC),"yyyymmddTHHMMss")*"-"*string(time_ns())
    NR.SQLite.execute(db,"INSERT INTO sessions VALUES (?,'plane',?,?,NULL)",(id,JSON.json(EB.mapstrings(metadata)),EB.UTC_NOW()))
    id
end
end_session!(db,id)=EB.end_session!(db,id)

"""Commit a terminal result and its Figure 4 path in one transaction."""
function store_observation!(db,iid,sid,tid,session,result;diagnostic=false,final_f=nothing,front_seconds=0.,
        final_f_reason="no finite final original-objective vector")
    path=get(result.metrics,:paths,nothing)
    if diagnostic
        path isa AbstractVector && length(path)==result.iterations+1 ||
            throw(ArgumentError("a Figure 4 path needs the initial point and every accepted iterate"))
        all(x->length(x)==2 && all(isfinite,x),path) && path[end]==result.x ||
            throw(ArgumentError("invalid two-minimizer path"))
    end
    EB.store_run!(db,iid,sid,tid,session,result;final_f,front_seconds,final_f_reason,
        after_insert=(db,id)->begin
            if diagnostic
                for (k,x) in enumerate(path)
                    NR.SQLite.execute(db,"INSERT INTO paths VALUES (?,?,?)",
                        (id,k-1,JSON.json(EB.exact_snapshot.(x))))
                end
            end
        end)
end

function environment_metadata()
    root=dirname(@__DIR__)
    sources=[joinpath(root,"src",file) for file in sort(readdir(joinpath(root,"src"))) if endswith(file,".jl")]
    append!(sources,[joinpath(@__DIR__,file) for file in ("PlaneBenchmark.jl","EuclideanBenchmark.jl",
        "NumericsResults.jl","results_store.jl","results_export.jl","results_report.jl",
        "results_cli.jl","paper_report.jl")])
    push!(sources,joinpath(root,"scripts","run_problem3.jl"))
    digest=IOBuffer()
    for path in sort(sources)
        write(digest,replace(relpath(path,root),'\\'=>'/'),"\n",read(path),"\n")
    end
    commit=try readchomp(`git -c safe.directory=$root -C $root rev-parse HEAD`) catch;nothing end
    Dict("runner_version"=>RUNNER_VERSION,"julia"=>string(VERSION),"threads"=>Threads.nthreads(),
        "cpu"=>Sys.CPU_NAME,"os"=>string(Sys.KERNEL),"blas_threads"=>PG.BLAS.get_num_threads(),
        "manifest_sha256"=>bytes2hex(sha256(read(joinpath(root,"Manifest.toml")))),
        "source_sha256"=>bytes2hex(sha256(take!(digest))),"commit"=>commit,
        "caps"=>EB.CAPS,"expected_runs"=>4598,
        "timing"=>"one measured call; independent assessment excluded from primary, included in run caps",
        "front_evaluation"=>"original objective values after solve, outside solver clocks and caps",
        "selection"=>"certified approximations to reflected analytic branches at the two-minimizer origin; exact shared start")
end

function warmup!(;io=stdout)
    println(io,"Unmeasured hyperbolic-plane compilation warm-up on small fixtures.");flush(io)
    for pattern in ("DCB","DC")
        m=length(pattern)
        p=PG.PlaneProblem(;pattern,anchors=fill([.1,0.],m),centers=fill(zeros(2),m),
            lambda=zeros(m),kappa=ones(m),radius=fill(1.25,m))
        settings=pattern=="DC" ? filter(s->s.method==:bento_subgradient,PG.plane_settings(p)) : PG.plane_settings(p)
        for setting in settings
            PG.solve_plane(p,zeros(2);setting,maxiter=1,track=false)
        end
    end
    println(io,"Compilation warm-up complete.");flush(io)
end

function final_observation(p,x;max_precision=1024)
    all(isfinite,x) || return (;values=nothing,precision=nothing,reason="nonfinite final coordinates")
    reason="no supported observer precision"
    for bits in (256,512,1024)
        bits<=max_precision || continue
        try
            b=PG.plane_bounds(p,x;bits)
            f=[Float64((sum(fb)+sum(gb))/2) for (fb,gb) in zip(b.smooth,b.support)]
            all(isfinite,f) && return (;values=f,precision=bits,reason=nothing)
            reason="nonfinite original objective values at $bits bits"
        catch err
            err isa InterruptException && rethrow()
            reason=sprint(showerror,err)*" (observer precision $bits)"
        end
    end
    (;values=nothing,precision=nothing,reason)
end
final_values(p,x)=final_observation(p,x).values

"""Run the full plane panel. Every committed terminal outcome is skipped on resume."""
function run_plane(database;io=stdout,solve_fn=PG.solve_plane,warmup_fn=warmup!,
        specs=work_specs(),metadata_fn=environment_metadata)
    Threads.nthreads()==1 || throw(ArgumentError("use julia --threads=1 for this benchmark"))
    PG.BLAS.set_num_threads(1)
    db=NR.open_results(database)
    session=nothing;started=time();completed_now=skipped=0
    try
        ensure_paths!(db)
        work=NamedTuple[]; cases=Dict{String,Any}()
        for item in specs
            p,starts,coords=get!(()->stored_case!(db,item),cases,item.key)
            tid=EB.store_setting!(db,item.stored_setting)
            if item.diagnostic
                selection=Dict("selection"=>string(item.selection),"underlying_setting"=>item.setting.id)
                existing=NR.query_one(db,"SELECT selection_json FROM settings WHERE setting_id=?",(tid,))["selection_json"]
                parsed=JSON.parse(existing)
                if isempty(parsed)
                    NR.SQLite.execute(db,"UPDATE settings SET selection_json=? WHERE setting_id=?",(JSON.json(selection),tid))
                else
                    parsed==selection || throw(ArgumentError("stored two-minimizer selection differs"))
                end
            end
            push!(work,merge(item,(;problem=p,x0=starts[item.start],iid=coords.instance_id,
                sid=coords.start_ids[item.start],tid)))
        end
        pending=count(w->!EB.completed(db,w.iid,w.sid,w.tid),work)
        println(io,"$pending measured calls pending; $(length(work)-pending) already committed. Total panel: $(length(work)).")
        flush(io)
        session=start_session!(db;metadata=metadata_fn())
        pending>0 && warmup_fn(;io)
        for (ordinal,w) in enumerate(work)
            if EB.completed(db,w.iid,w.sid,w.tid)
                skipped+=1;continue
            end
            cpu0=PG._experiment_cpu_seconds()
            result=solve_fn(w.problem,copy(w.x0);setting=w.setting,track=false,
                selection=w.selection,retain_path=w.diagnostic)
            result.metrics[:process_cpu_seconds]=max(0.,PG._experiment_cpu_seconds()-cpu0)
            front_started=time();observed=final_observation(w.problem,result.x);front_seconds=time()-front_started
            if observed.precision!==nothing
                get!(result.metrics,:counters,Dict{Symbol,Any}())[:final_f_precision]=observed.precision
            end
            store_observation!(db,w.iid,w.sid,w.tid,session,result;diagnostic=w.diagnostic,
                final_f=observed.values,final_f_reason=observed.reason,front_seconds)
            completed_now+=1
            @printf(io,"[%d/%d] %s start=%d %s status=%s primary_s=%.6g\n",ordinal,length(work),w.key,
                w.start,w.stored_setting.id,string(result.flag),EB.metric(result,:primary_seconds,result.cpu_time))
            flush(io)
        end
        counts=NR.query_rows(db,"""SELECT block,setting_key,status,count(*) AS n FROM runs
            JOIN instances USING(instance_id) JOIN settings USING(setting_id)
            WHERE problem='P3' GROUP BY block,setting_key,status ORDER BY block,setting_key,status""")
        summary=Dict("completed"=>completed_now,"skipped"=>skipped,"elapsed_seconds"=>time()-started,"outcomes"=>counts)
        println(io,JSON.json(summary));flush(io)
        summary
    finally
        session!==nothing && end_session!(db,session)
        try
            NR.SQLite.execute(db,"PRAGMA wal_checkpoint(TRUNCATE)")
        finally
            NR.DBInterface.close!(db)
        end
    end
end
end
