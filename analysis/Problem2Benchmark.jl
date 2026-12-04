module Problem2Benchmark
using ProxGradCMOPHM, JSON
import ProxGradCMOPHM as PG
include("NumericsResults.jl")
const NR=NumericsResults
const ROOT=normpath(joinpath(@__DIR__,".."))

run_args(args)=NR.results_args(args,("database",))
panel_work(records)=PG.experiment_work(:counting;records)

"""Run the published Problem 2 panel and import its compact observations."""
function run_problem2(database;root=ROOT,io=stdout,manifest_fn=PG.read_experiment_manifest,
        warmup_fn=PG.experiment_warmup!,execute_fn=PG.experiment_execute!,export_fn=NR.export_p2,
        solve_fn=nothing)
    PG.BLAS.set_num_threads(1)
    PG.runtime_guard()
    manifest=manifest_fn(;root,verify=true)
    records=Dict(r["instance_key"]=>r for r in manifest["inputs"])
    tasks=panel_work(manifest["inputs"])
    work_path=splitext(abspath(database))[1]*"-problem2-work.sqlite"
    fingerprint=PG.experiment_fingerprint(root,manifest["sha256"];scope="problem2")
    db=PG.experiment_open_store(work_path;fingerprint)
    session=nothing
    try
        PG.experiment_save_work!(db,tasks)
        pending=any(t->t["state"]!="done",PG.experiment_work_status(db))
        if pending
            warmup_fn(;root,io,solve_fn)
            metadata=PG.experiment_session_metadata(;purpose="problem2")
            session=PG.experiment_start_session!(db,metadata)
            PG.experiment_recover!(db,session)
            loader=task->begin
                problem,starts=PG.experiment_input(records[task["instance_key"]];root)
                problem,starts[task["start_id"]]
            end
            execute_fn(db,tasks,session;loader,solve_fn,io)
        end
    finally
        try
            session===nothing || PG.experiment_end_session!(db,session)
        finally
            PG.experiment_close_store!(db)
        end
    end
    export_fn(work_path,abspath(database);expected=nothing,io)
end
end
