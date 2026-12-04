if !isdefined(@__MODULE__, :NumericsResults)
    include(joinpath(@__DIR__, "..", "analysis", "NumericsResults.jl"))
end
const NR = NumericsResults
import SQLite, JSON

function compact_fixture(path)
    db=SQLite.DB(path)
    for sql in (
        "CREATE TABLE experiment_identity (fingerprint_json TEXT)",
        "CREATE TABLE experiment_sessions (session_id TEXT,metadata_json TEXT,started_at TEXT,ended_at TEXT)",
        "CREATE TABLE experiment_tasks (task_key TEXT,phase TEXT,ordinal INTEGER,task_json TEXT,state TEXT,selected_attempt_id INTEGER)",
        "CREATE TABLE experiment_attempts (attempt_id INTEGER,session_id TEXT,state TEXT)",
        "CREATE TABLE experiment_runs (run_id INTEGER,attempt_id INTEGER,status TEXT,summary_json TEXT,committed_at TEXT)",
        "CREATE TABLE experiment_histories (run_id INTEGER,sequence INTEGER,copy_index INTEGER,payload_json TEXT)",
        "CREATE TABLE experiment_trials (run_id INTEGER,sequence INTEGER,copy_index INTEGER,payload_json TEXT)")
        SQLite.execute(db,sql)
    end
    SQLite.execute(db,"INSERT INTO experiment_identity VALUES (?)",(JSON.json(Dict("source_sha256"=>"original", "settings"=>[Dict("id"=>"explicit_n0_spectral","method"=>"core","control"=>"N0","beta_rule"=>"spectral") ])),))
    SQLite.execute(db,"INSERT INTO experiment_sessions VALUES ('old',?, 'before','after')",(JSON.json(Dict("julia"=>"1.10.12","cpu"=>"test")),))
    for (id,status,phase) in ((1,"success","counting"),(2,"fail_time","counting"),(3,"success","timing"))
        task=Dict("instance_key"=>"case", "instance"=>Dict("block"=>"main","d"=>2,"q"=>100,"m"=>2),
            "start_id"=>id==2 ? 2 : 1,"setting"=>"explicit_n0_spectral","initialization"=>"G0")
        summary=Dict("status"=>status,"iterations"=>1,"model_solves"=>2,"g_evals"=>0,"f_evals_rejected"=>5,"f_evals_accepted"=>0,
            "support_native_errors"=>2,"support_native_errors_known_total"=>2,"native_attempts"=>4,
            "primary_seconds"=>1.0,"inclusive_seconds"=>1.2,"process_cpu_seconds"=>0.8,"time_model"=>0.5,"time_assess"=>0.2,
            "time_limit"=>120,"inner_time_limit"=>30,"maxiter"=>2000,"maxcalls"=>10000,"tolerance"=>1e-6,
            "final_current_interval_available"=>id==1,"final_crit_lower"=>Dict("numerator"=>"1","denominator"=>"10000000"),
            "final_crit_upper"=>Dict("numerator"=>"2","denominator"=>"10000000"),"final_criticality_source"=>"reference_beta_one",
            "final_criticality_beta"=>1,"final_criticality_parameter_name"=>"beta","final_criticality_parameter"=>1,"final_criticality_iterate"=>1,
            "final_criticality_theta_lower"=>Dict("numerator"=>"-2","denominator"=>"10000000"),
            "final_criticality_theta_upper"=>Dict("numerator"=>"-1","denominator"=>"10000000"),
            "vnorm_final"=>0.001,"native_direction_iterate"=>0,
            "audit"=>Dict("unwanted"=>repeat("x",10000)),"x_final"=>Dict("z"=>[1,2]))
        SQLite.execute(db,"INSERT INTO experiment_tasks VALUES (?,?,?,?,?,?)",("t$id",phase,id,JSON.json(task),"done",id))
        SQLite.execute(db,"INSERT INTO experiment_attempts VALUES (?, 'old', 'complete')",(id,))
        SQLite.execute(db,"INSERT INTO experiment_runs VALUES (?,?,?,?, 'finished')",(id,id,status,JSON.json(summary)))
        h=Dict("k"=>0,"accepted"=>true,"status"=>"accepted","beta"=>2,"theta_lower"=>-2e-4,"theta_upper"=>-1e-4,
            "vnorm"=>0.1,"vnorm_bounds"=>[0.09,0.11],"F"=>[[2,3],[4,5]])
        SQLite.execute(db,"INSERT INTO experiment_histories VALUES (?,1,1,?)",(id,JSON.json(h)))
        SQLite.execute(db,"INSERT INTO experiment_trials VALUES (?,1,1,?)",(id,JSON.json(Dict("status"=>"accepted","f_evals"=>3))))
        if id==1
            # Terminal beta is native even when theta belongs to a beta-one assessment.
            SQLite.execute(db,"INSERT INTO experiment_histories VALUES (?,2,1,?)",(id,JSON.json(Dict("k"=>1,"accepted"=>false,"status"=>"terminal","beta"=>0.05,"theta_lower"=>-2e-7,"theta_upper"=>-1e-7,"F"=>[[1,2],[3,4]]))))
        end
    end
    DBInterface.close!(db)
end

@testset "Compact selected results are present" begin
    @test isdefined(NR,:export_p2)
end
if isdefined(NR,:export_p2)
@testset "Compact export preserves selections, limits and missing final-point data" begin
    mktempdir() do dir
        source=joinpath(dir,"source.db"); target=joinpath(dir,"compact.db")
        compact_fixture(source)
        original=read(source)
        ro=NR.readonly_db(source)
        @test_throws Exception SQLite.execute(ro,"DELETE FROM experiment_runs")
        DBInterface.close!(ro)
        @test_throws ArgumentError NR.export_p2(source,source;expected=nothing)
        result=NR.export_p2(source,target;expected=nothing,io=devnull)
        @test result["runs"]==2
        @test result["statuses"]==Dict("success"=>1,"fail_time"=>1)
        @test result["instances"]==1 && result["starts"]==2 && result["settings"]==1
        @test read(source)==original
        db=NR.readonly_db(target)
        rows=NR.report_rows(db)
        @test length(rows)==2
        success=only(filter(r->r["status"]=="success",rows))
        failed=only(filter(r->r["status"]=="fail_time",rows))
        @test success["counters"]["f_evals_rejected"]==5
        @test success["counters"]["f_evals_accepted"]==3
        @test success["counters"]["source_f_evals_accepted"]==0
        @test success["counters"]["support_native_errors"]==2
        @test success["counters"]["support_native_errors_known_total"]==2
        @test success["counters"]["native_attempts"]==4
        certificate=JSON.parse(success["final_interval_json"])
        @test certificate["final_criticality_beta"]==1
        @test certificate["final_criticality_iterate"]==1
        @test certificate["source_theta_lower"]["numerator"]=="-2"
        @test success["caps"]["inner_time_limit"]==30
        @test success["primary_seconds"]==1
        @test success["final_crit_lower"]<=1e-7 && success["final_crit_upper"]>=2e-7
        @test failed["final_crit_lower"]===nothing
        @test success["final_f_json"]!==nothing
        @test failed["final_f_json"]===nothing
        @test failed["final_f_reason"]!==nothing
        @test success["final_vnorm"]===nothing
        @test success["last_native_iterate"]==0
        @test success["last_native_vnorm"]>=0.001
        traces=NR.trace_rows(db)
        @test length(traces)==2 # only eligible start 1, counting phase
        trace=first(traces)
        @test trace["reference_upper"]>=2e-4
        @test trace["reference_lower"]<=5e-5
        terminal=last(traces)
        @test terminal["native_upper"]===nothing
        @test 2e-7<=terminal["reference_upper"]<2.1e-7
        columns=Set(String(r.name) for r in DBInterface.execute(db,"PRAGMA table_info(runs)"))
        @test !("x_final" in columns)
        @test !occursin("unwanted",read(target,String))
        DBInterface.close!(db)
        @test NR.export_p2(source,target;expected=nothing,io=devnull)["imported"]==0
        @test NR.export_p2(source,target;expected=nothing,io=devnull)["runs"]==2
        @test_throws ArgumentError NR.export_p2(source,target;expected=Dict("runs"=>3),io=devnull)
    end
end
end

@testset "Report command options" begin
    @test NR.results_args(["--database=a","--front=b","--output=c"],("database","front","output"))["front"]=="b"
    @test_throws ArgumentError NR.results_args(["--database=a"],("database","front","output"))
end
