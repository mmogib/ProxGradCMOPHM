using .NumericsResults
import SQLite, JSON, DBInterface

if isdefined(NumericsResults,:PAPER_METRIC_LABELS)
    @testset "Every SPD work metric has a report label" begin
        @test all(k->haskey(NumericsResults.PAPER_METRIC_LABELS,k),NumericsResults.PAPER_SPD_WORK_METRICS)
        @test all(k->!occursin("COBYLA",NumericsResults.PAPER_METRIC_LABELS[k]),NumericsResults.PAPER_SPD_WORK_METRICS)
    end
end

@testset "P4 report switches to SQP-GS at registration, including zero and partial runs" begin
    mktempdir() do dir
        db=NumericsResults.open_results(joinpath(dir,"family.sqlite"))
        try
            SQLite.execute(db,"INSERT INTO instances VALUES (1,'P4','local','likelihood_n3_m2','{\"n\":3,\"m\":2}',NULL)")
            for j in 1:2
                SQLite.execute(db,"INSERT INTO starts VALUES (?,1,?,?,NULL)",(j,string(j),j))
            end
            SQLite.execute(db,"INSERT INTO sessions VALUES ('test','spd','{}',NULL,NULL)")
            SQLite.execute(db,"INSERT INTO settings VALUES (1,'explicit_n0_fixed','core','N0','fixed','G0','{}','{}')")
            SQLite.execute(db,"""INSERT INTO runs(run_id,instance_id,start_id,setting_id,session_id,status,
                iterations,primary_seconds,counters_json,times_json,caps_json)
                VALUES (1,1,1,1,'test','local_threshold_met',2,1,'{}','{}','{}')""")
            SQLite.execute(db,"CREATE TABLE local_results(run_id INTEGER PRIMARY KEY REFERENCES runs,measure REAL,source TEXT,reason TEXT,beta REAL,value REAL,box_activity_json TEXT)")
            SQLite.execute(db,"INSERT INTO local_results VALUES (1,5e-7,'local_beta_one',NULL,1,-5e-7,NULL)")
            @test length(NumericsResults.paper_data(db)["runs"])==1
            params=JSON.json(Dict("base_setting"=>"explicit_n0_fixed","oracle"=>"sqpgs","oracle_version"=>"1.0.0"))
            SQLite.execute(db,"INSERT INTO settings VALUES (2,'explicit_n0_fixed__spd_sqpgs_v1','core','N0','fixed','G0','{}',?)",(params,))
            empty=NumericsResults.paper_data(db)
            @test isempty(empty["runs"])
            @test empty["p4_selection"]["oracle"]=="sqpgs"
            @test length(empty["inventory"])==2
            z=NumericsResults.paper_statistics(empty["runs"];inventory=empty["inventory"])
            outcome=only(filter(r->r["group"]=="P4" && r["setting"]=="explicit_n0_fixed",z["outcomes"]))
            @test outcome["observed"]==0 && outcome["missing"]==2
            SQLite.execute(db,"""INSERT INTO runs(run_id,instance_id,start_id,setting_id,session_id,status,
                iterations,primary_seconds,counters_json,times_json,caps_json)
                VALUES (2,1,2,2,'test','local_threshold_met',2,2,'{\"spd_rounding_moves\":1}',
                '{\"spd_largest_box_violation\":1e-9,\"spd_largest_rounding_move\":2e-9}','{}')""")
            SQLite.execute(db,"INSERT INTO local_results VALUES (2,4e-7,'local_beta_one',NULL,1,-4e-7,NULL)")
            data=NumericsResults.paper_data(db)
            @test only(data["runs"])["run_id"]==2
            @test only(data["runs"])["setting"]=="explicit_n0_fixed"
            @test only(data["runs"])["stored_setting"]=="explicit_n0_fixed__spd_sqpgs_v1"
            s=NumericsResults.paper_statistics(data["runs"];inventory=data["inventory"])
            outcome=only(filter(r->r["group"]=="P4" && r["setting"]=="explicit_n0_fixed",s["outcomes"]))
            @test outcome["observed"]==outcome["success"]==outcome["missing"]==1
            @test only(NumericsResults.paper_inventory(data["inventory"],data["runs"]))["multiobjective_runs"]==1
            @test only(NumericsResults.paper_spd_activity(data["runs"]))["runs"]==1
            SQLite.execute(db,"""INSERT INTO runs(run_id,instance_id,start_id,setting_id,session_id,status,
                iterations,primary_seconds,counters_json,times_json,caps_json)
                VALUES (3,1,1,2,'test','fail_inner_local',2,3,'{\"spd_rounding_moves\":2}',
                '{\"spd_largest_box_violation\":2e-9,\"spd_largest_rounding_move\":1e-9}','{}')""")
            SQLite.execute(db,"INSERT INTO local_results VALUES (3,NULL,'unavailable','fixture failure',NULL,NULL,NULL)")
            complete=NumericsResults.paper_data(db)
            @test length(complete["runs"])==2
            solver=only(NumericsResults.paper_spd_solver_statistics(complete["runs"]))
            @test solver["counters"]["spd_rounding_moves"]==3
            @test solver["maxima"]["spd_largest_box_violation"]==2e-9
            @test solver["maxima"]["spd_largest_rounding_move"]==2e-9
        finally DBInterface.close!(db) end
    end
end
