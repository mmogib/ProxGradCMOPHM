module SPDSQPBenchmark
using ProxGradCMOPHM, Dates, JSON, SHA, Printf
import ProxGradCMOPHM as PG
include("SPDBenchmark.jl")
const SB=SPDBenchmark
const EB=SB.EB
const NR=SB.NR
const RUNNER_VERSION="1.0.0"
const ORACLE_VERSION="1.0.0"
const SETTING_SUFFIX="__spd_sqpgs_v1"
run_args(args)=NR.results_args(args,("database",))

settings()=[merge(s,(;id=s.id*SETTING_SUFFIX,base_setting=s.id,oracle="sqpgs",
    oracle_version=ORACLE_VERSION)) for s in PG.spd_settings()]
work_specs(;cases=SB.case_specs())=[(;case=c,key=SB.case_key(c),start,setting)
    for c in cases for start in 1:5 for setting in settings()]

function store_setting!(db,setting)
    expected=EB.mapstrings(setting)
    setting.oracle=="sqpgs" && setting.oracle_version==ORACLE_VERSION &&
        setting.id==setting.base_setting*SETTING_SUFFIX || throw(ArgumentError("invalid SQP-GS setting"))
    row=NR.query_one(db,"SELECT * FROM settings WHERE setting_key=?",(setting.id,))
    if row!==nothing
        JSON.parse(row["parameters_json"])==expected || throw(ArgumentError("stored SQP-GS setting differs: $(setting.id)"))
    end
    EB.store_setting!(db,setting)
end

"""Load stored Problem 4 inputs or generate the paper's deterministic inputs."""
stored_case(db,item)=SB.stored_case!(db,item)

function environment_metadata()
    root=dirname(@__DIR__)
    paths=[joinpath(root,"src",f) for f in readdir(joinpath(root,"src")) if endswith(f,".jl")]
    append!(paths,[joinpath(@__DIR__,f) for f in ("SPDSQPBenchmark.jl",
        "SPDBenchmark.jl","EuclideanBenchmark.jl","NumericsResults.jl",
        "results_store.jl","results_report.jl","paper_report.jl")])
    push!(paths,joinpath(root,"scripts","run_problem4.jl"))
    digest=IOBuffer()
    for path in sort(paths)
        write(digest,replace(relpath(path,root),'\\'=>'/'),"\n",read(path),"\n")
    end
    Dict("runner_version"=>RUNNER_VERSION,"oracle"=>"sqpgs","oracle_version"=>ORACLE_VERSION,
        "julia"=>string(VERSION),"threads"=>Threads.nthreads(),"blas_threads"=>PG.BLAS.get_num_threads(),
        "cpu"=>Sys.CPU_NAME,"os"=>string(Sys.KERNEL),
        "manifest_sha256"=>bytes2hex(sha256(read(joinpath(root,"Manifest.toml")))),
        "source_sha256"=>bytes2hex(sha256(take!(digest))),
        "caps"=>EB.mapstrings(PG.SPD_METHOD_DEFAULTS),"oracle_defaults"=>EB.mapstrings(PG.SPD_SQPGS_DEFAULTS),
        "settings"=>EB.mapstrings(settings()),"expected_runs"=>1920,
        "warmup"=>"three QP backend modes and a BigFloat SQP core fixture, then analytic native iteration and BigFloat SPD callbacks, then all sixteen outer methods on a two-dimensional fixture for up to two outer updates with default native settings, model cap=30 seconds, run cap=120 seconds; accepted-step and transported-start coverage required; unmeasured",
        "threshold"=>"local beta-one threshold met; not certified",
        "timing"=>"one measured call; assessment excluded from primary, retained in run caps")
end

function start_session!(db,kind,metadata)
    id=kind*"-"*Dates.format(Dates.now(Dates.UTC),"yyyymmddTHHMMss")*"-"*string(time_ns())
    # Resume retains the source and runtime identity.
    for row in NR.query_rows(db,"SELECT metadata_json FROM sessions WHERE kind=?",(kind,))
        old=JSON.parse(row["metadata_json"])
        old==EB.mapstrings(metadata) || throw(ArgumentError("SQP-GS session environment/source differs; resume on the recorded source"))
    end
    NR.SQLite.execute(db,"INSERT INTO sessions VALUES (?,?,?,?,NULL)",
        (id,kind,JSON.json(EB.mapstrings(metadata)),EB.UTC_NOW()))
    id
end

function warmup!(;io=stdout)
    PG._sqpgs_qp_warmup!()
    println(io,"Unmeasured SQP-GS compilation warm-up on a small SPD fixture.");flush(io)
    S=Matrix(PG.Diagonal([1.1,.9]));p=PG.SPDProblem(;Si=[S,S])
    x=PG.spd_pack(Matrix{Float64}(PG.I,2,2))
    ledger=PG.EuclideanLedger(;time_limit=120.,inner_time_limit=120.)
    req=PG._spd_sqpgs_request(p,x,1.;ledger,
        settings=merge(PG.SPD_SQPGS_DEFAULTS,(;iter_max=1)))
    z=BigFloat.([zeros(length(x));0.])
    PG._spd_sqpgs_terms(req,z);PG._spd_sqpgs_values(req,z)
    PG._spd_sqpgs_native_solve(req,zeros(length(x)),PG._spd_remaining(req))
    completed=String[]
    for setting in PG.spd_settings()
        result=PG.solve_spd(p,x;setting,maxiter=2,track=false,
            model=PG.spd_sqpgs_model,time_limit=120.,inner_time_limit=30.)
        counts=result.metrics[:counters]
        result.flag in (:fail_maxit,:local_threshold_met) && result.iterations>=1 &&
            get(counts,:accepted_trials,0)>=1 && get(counts,:parallel_transport_calls,0)>=1 ||
            error("SQP-GS warm-up did not exercise accepted and transported paths for $(setting.id): $(result.flag)")
        push!(completed,setting.id)
    end
    println(io,"Compilation warm-up complete: $(length(completed)) settings accepted an outer step.");flush(io)
    (;settings=completed)
end

sqpgs_solve(p,x;kwargs...)=PG.solve_spd(p,x;kwargs...,model=PG.spd_sqpgs_model)

"""Problem 4 SQP-GS calls; every committed terminal outcome is skipped."""
function run_spd(database;io=stdout,
        solve_fn=sqpgs_solve,warmup_fn=warmup!,specs=work_specs(),metadata_fn=environment_metadata)
    Threads.nthreads()==1 || throw(ArgumentError("use julia --threads=1 for this benchmark"))
    PG.BLAS.set_num_threads(1)
    db=NR.open_results(database);session=nothing;started=time();completed_now=skipped=0
    try
        work=NamedTuple[];cases=Dict{String,Any}()
        # Verify all archived inputs before registration switches report selection.
        for item in specs
            p,starts,coords=get!(()->stored_case(db,item),cases,item.key)
            push!(work,merge(item,(;problem=p,x0=starts[item.start],iid=coords.instance_id,
                sid=coords.start_ids[item.start])))
        end
        SB.ensure_local_results!(db)
        tids=NR.transaction(db) do
            Dict(s.id=>store_setting!(db,s) for s in settings())
        end
        pending=count(w->!EB.completed(db,w.iid,w.sid,tids[w.setting.id]),work)
        println(io,"$pending SQP-GS calls pending; $(length(work)-pending) already committed. Total panel: $(length(work)).");flush(io)
        pending==0 && return Dict("completed"=>0,"skipped"=>length(work),"elapsed_seconds"=>time()-started)
        session=start_session!(db,"spd_sqpgs_v1",EB.mapstrings(metadata_fn()))
        pending>0 && warmup_fn(;io)
        bases=Dict(s.id=>s for s in PG.spd_settings())
        for (ordinal,w) in enumerate(work)
            tid=tids[w.setting.id]
            if EB.completed(db,w.iid,w.sid,tid)
                skipped+=1;continue
            end
            result=EB.measure_solve(solve_fn,w.problem,w.x0;setting=bases[w.setting.base_setting])
            obs_started=time();observed=SB.final_observation(w.problem,result.x);front_seconds=time()-obs_started
            SB.store_observation!(db,w.iid,w.sid,tid,session,result;activity=observed.activity,
                final_f=observed.values,final_f_reason=observed.reason,front_seconds)
            completed_now+=1
            @printf(io,"[%d/%d] %s start=%d %s status=%s primary_s=%.6g\n",ordinal,length(work),w.key,
                w.start,w.setting.id,string(result.flag),EB.metric(result,:primary_seconds,result.cpu_time));flush(io)
        end
        outcomes=NR.query_rows(db,"""SELECT block,setting_key,status,count(*) AS n FROM runs
            JOIN instances USING(instance_id) JOIN settings USING(setting_id) WHERE problem='P4'
            AND json_extract(settings.parameters_json,'\$.oracle')='sqpgs'
            AND json_extract(settings.parameters_json,'\$.oracle_version')='1.0.0'
            GROUP BY block,setting_key,status ORDER BY block,setting_key,status""")
        summary=Dict("completed"=>completed_now,"skipped"=>skipped,"elapsed_seconds"=>time()-started,"outcomes"=>outcomes)
        println(io,JSON.json(summary));flush(io);summary
    finally
        session!==nothing && EB.end_session!(db,session)
        try NR.SQLite.execute(db,"PRAGMA wal_checkpoint(TRUNCATE)")
        finally NR.DBInterface.close!(db) end
    end
end

end
