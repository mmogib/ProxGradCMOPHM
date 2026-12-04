module SPDBenchmark
using ProxGradCMOPHM, Dates, JSON, SHA, Printf
import ProxGradCMOPHM as PG
include("EuclideanBenchmark.jl")
const EB=EuclideanBenchmark
const NR=EB.NR
const RUNNER_VERSION="1.0.0"
run_args(args)=NR.results_args(args,("database",))
case_specs()=[(;n,m,loss,base_id) for loss in (:likelihood,:frobenius)
    for n in (3,5) for m in (2,3) for base_id in 1:3]
case_key(c)="spd-$(c.loss)-n$(c.n)-m$(c.m)-base$(c.base_id)-v1"
function ensure_local_results!(db)
    NR.SQLite.execute(db,"""CREATE TABLE IF NOT EXISTS local_results (
        run_id INTEGER PRIMARY KEY REFERENCES runs ON DELETE CASCADE,
        measure REAL,source TEXT,reason TEXT,beta REAL,value REAL,
        box_activity_json TEXT)""")
end

function store_case!(db,key,p)
    data=EB.mapstrings(PG.spd_data(p));starts=PG.spd_starts(p)
    NR.transaction(db) do
        row=NR.query_one(db,"SELECT * FROM instances WHERE problem='P4' AND instance_key=?",(key,))
        block="$(p.loss)_n$(p.n)_m$(p.m)"
        if row===nothing
            params=Dict("n"=>p.n,"m"=>p.m,"loss"=>string(p.loss),"base_id"=>p.base_id,
                "method_starts"=>length(starts),"runner_version"=>RUNNER_VERSION,
                "point_format"=>"Frobenius-orthonormal symmetric coordinates; diagonal then column-major upper triangle",
                "threshold_kind"=>"local threshold met; not certified")
            NR.SQLite.execute(db,"INSERT INTO instances(problem,instance_key,block,parameters_json,data) VALUES ('P4',?,?,?,?)",
                (key,block,JSON.json(params),EB.blob(data)))
            row=NR.query_one(db,"SELECT * FROM instances WHERE problem='P4' AND instance_key=?",(key,))
        else
            row["block"]==block && EB.unblob(row["data"])==data || throw(ArgumentError("stored SPD input differs: $key"))
        end
        iid=row["instance_id"]
        ids=[EB.store_start!(db,iid,string(j),j,x) for (j,x) in enumerate(starts)]
        (instance_id=iid,start_ids=ids)
    end
end

function stored_case!(db,item)
    row=NR.query_one(db,"SELECT data FROM instances WHERE problem='P4' AND instance_key=?",(item.key,))
    c=item.case
    p=row===nothing ? PG.spd_instance(c.n,c.m,c.loss,c.base_id) : PG.spd_from_data(EB.unblob(row["data"]))
    (p.n,p.m,p.loss,p.base_id)==(c.n,c.m,c.loss,c.base_id) ||
        throw(ArgumentError("stored Problem 4 input differs from its requested case: $(item.key)"))
    p,PG.spd_starts(p),store_case!(db,item.key,p)
end

function start_session!(db;metadata=Dict())
    id="spd-"*Dates.format(Dates.now(Dates.UTC),"yyyymmddTHHMMss")*"-"*string(time_ns())
    NR.SQLite.execute(db,"INSERT INTO sessions VALUES (?,'spd',?,?,NULL)",(id,JSON.json(EB.mapstrings(metadata)),EB.UTC_NOW()))
    id
end
end_session!(db,id)=EB.end_session!(db,id)

function store_observation!(db,iid,sid,tid,session,result;activity=nothing,final_f=nothing,
        front_seconds=0.,final_f_reason="no finite final original-objective vector")
    result.flag==:success && throw(ArgumentError("SPD threshold outcomes must be labelled local"))
    result.converged==(result.flag==:local_threshold_met) || throw(ArgumentError("inconsistent local outcome"))
    all(key->EB.metric(result,key)===nothing,(:final_crit_lower,:final_crit_upper)) ||
        throw(ArgumentError("a local SPD result cannot supply global criticality bounds"))
    measure=EB.metric(result,:final_local_measure)
    if result.converged
        measure isa Real && isfinite(measure) && 0<=measure<=1e-6 || throw(ArgumentError("invalid local threshold value"))
    end
    source=EB.metric(result,:final_local_source)
    reason=EB.metric(result,:final_local_reason)
    EB.store_run!(db,iid,sid,tid,session,result;final_f,front_seconds,final_f_reason,
        after_insert=(db,id)->NR.SQLite.execute(db,"INSERT INTO local_results VALUES (?,?,?,?,?,?,?)",
            (id,measure,source===nothing ? nothing : string(source),reason,
                EB.metric(result,:final_local_beta),EB.metric(result,:final_local_value),
                activity===nothing ? nothing : JSON.json(EB.mapstrings(activity)))))
end

function final_observation(p,x)
    try
        b=PG.spd_bounds(p,x)
        f=[Float64((sum(fb)+sum(gb))/2) for (fb,gb) in zip(b.smooth,b.support)]
        all(isfinite,f) || return (;values=nothing,activity=nothing,reason="nonfinite final objectives")
        (;values=f,activity=PG.spd_activity(p,x),reason=nothing)
    catch err
        err isa InterruptException && rethrow()
        (;values=nothing,activity=nothing,reason=sprint(showerror,err))
    end
end

end
