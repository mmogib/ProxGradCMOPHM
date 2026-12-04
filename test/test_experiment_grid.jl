@testset "Benchmark grid and frozen work identities" begin
    P = ProxGradCMOPHM
    settings = experiment_settings()
    @test length(settings) == 14
    @test length(unique(s["id"] for s in settings)) == 14
    @test Set(s["method"] for s in settings) ==
        Set(["core", "full_objective", "parameter", "lipschitz", "regularization"])
    @test all(Set(keys(s)) == Set(["id", "method", "control", "beta_rule"]) for s in settings)
    pairs = experiment_pairs()
    @test length(pairs) == length(unique(p.id for p in pairs)) == 21
    @test length(unique((p.left, p.right) for p in pairs)) == 21
    @test all(p.left in [s["id"] for s in settings] && p.right in [s["id"] for s in settings]
        for p in pairs)
    @test Dict(g => count(p -> p.group == g, pairs) for g in unique(p.group for p in pairs)) ==
        Dict("headline" => 4, "smooth_trials" => 2, "model_resolves" => 5,
             "controls" => 6, "beta_policy" => 4)

    records = experiment_grid()
    @test length(records) == 276
    @test sum(r["starts"] for r in records) == 1740
    @test length(experiment_grid(; warmup=true)) == 80
    @test all(r["base_id"] == 0 for r in experiment_grid(; warmup=true))
    @test all(r["base_id"] > 0 for r in records)
    @test length(unique(P._experiment_instance_key(r) for r in records)) == 276
    @test Dict(b => count(r -> r["block"] == b, records) for b in
        ["main", "extension", "c1", "robust", "cauchy"]) ==
        Dict("main" => 72, "extension" => 24, "c1" => 108, "robust" => 24, "cauchy" => 48)
    @test all(r["q"] in (20,100) for r in records if r["block"] == "robust")
    @test all(r["q"] in (20,100) for r in experiment_grid(; warmup=true) if r["block"] == "robust")
    @test any(r["q"] == 1000 for r in records if r["block"] != "robust")
    @test length(robust_configurations()) == 12
    @test sum(r["starts"] for r in records if r["block"] == "robust") == 120
    c1 = filter(r -> r["block"] == "c1" && r["q"] == 20 && r["m"] == 2 && r["base_id"] == 2, records)
    main = only(filter(r -> r["block"] == "main" && r["q"] == 20 && r["m"] == 2 && r["base_id"] == 3, records))
    @test length(c1) == 6
    @test length(unique(r["cluster_id"] for r in c1)) == 1
    @test all(r["pooled_cluster_id"] == main["pooled_cluster_id"] for r in c1)
    cauchy = filter(r -> r["block"] == "cauchy" && r["d"] == 5 &&
        r["q"] == 20 && r["m"] == 2 && r["base_id"] == 1, records)
    @test length(cauchy) == 2
    @test length(unique(r["cluster_id"] for r in cauchy)) == 1

    counting = experiment_work(:counting)
    @test length(counting) == 23820
    @test [count(t -> t["priority"] == p, counting) for p in 1:4] == [3756, 7512, 7512, 5040]
    @test issorted(t["priority"] for t in counting)
    @test length(unique(t["key"] for t in counting)) == length(counting)
    @test counting == experiment_work(:counting)
    @test P._experiment_hash(Dict("b" => 2, "a" => 1)) ==
        P._experiment_hash(Dict("a" => 1, "b" => 2))
    @test all(!(t["instance"]["block"] == "c1" && t["setting"] == "lipschitz") for t in counting)
    @test all(Set(keys(t)) == Set(["key", "phase", "instance_key", "instance", "setting",
        "start_id", "initialization", "beta", "gap_abs", "gap_rel", "rate_mode", "priority",
        "replicate", "copies", "group_key", "ordinal"]) for t in counting)
    @test length(experiment_work(:initialization)) == 7680
    @test length(experiment_work(:accuracy)) == 1084
    @test length(unique(t["instance_key"] for t in experiment_work(:accuracy))) == 80
    @test length(experiment_work(:stepsize)) == 640
    rate = experiment_work(:rate)
    @test length(rate) == 108
    @test count(t -> t["instance"]["block"] == "c1", rate) == 36
    @test all(t["rate_mode"] && t["gap_abs"] == 1e-10 for t in rate)
    @test all(!occursin("n2", t["setting"]) for t in rate)
    @test_throws ArgumentError experiment_work(:unknown)
    @test_throws ArgumentError experiment_work(:timing)

    rows = [merge(t, Dict("outer_seconds" => 0.4, "time_inclusive" => 0.1))
        for t in counting if t["start_id"] == 1]
    timed = experiment_work(:timing; counting=rows)
    @test length(timed) == 11268
    @test length(unique(t["group_key"] for t in timed)) == 276
    @test all(t["copies"] == 3 for t in timed)
    @test timed == experiment_work(:timing; counting=reverse(rows))
    for group in unique(t["group_key"] for t in timed)
        tasks = filter(t -> t["group_key"] == group, timed)
        @test issorted(t["replicate"] for t in tasks)
        for rep in 1:3
            round = filter(t -> t["replicate"] == rep, tasks)
            @test length(round) == length(unique(t["setting"] for t in round))
        end
    end
    tiny = records[1:1]
    first_tasks = experiment_work(:counting; records=tiny)
    @test experiment_work(:counting; records=records[1:2]) ==
        experiment_work(:counting; records=reverse(records[1:2]))
    t = first(first_tasks)
    @test t["key"] == P._experiment_task(t["instance"], t["setting"], :counting;
        start_id=t["start_id"])["key"]
    @test t["key"] != P._experiment_task(t["instance"], t["setting"], :counting;
        start_id=t["start_id"], beta=4.0)["key"]
    bykey = [Dict("key" => t["key"], "time_inclusive" => 2.0)
        for t in first_tasks if t["start_id"] == 1]
    @test all(t["copies"] == 1 for t in experiment_work(:timing; records=tiny, counting=bykey))
    bykey[1]["time_inclusive"] = 0.0
    @test_throws ArgumentError experiment_work(:timing; records=tiny, counting=bykey)
end
