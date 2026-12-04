@testset "Prepared benchmark inputs are portable and checked" begin
    P = ProxGradCMOPHM
    mktempdir() do root
        specs = [Dict{String,Any}("block" => "main", "d" => 2, "q" => 2,
            "m" => 2, "base_id" => 1, "starts" => 2)]
        calls = Ref(0)
        instance_fn(; kwargs...) = (calls[] += 1; generate_instance(; kwargs...))
        manifest = prepare_experiment_inputs(; root, records=specs, instance_fn)
        @test calls[] == 1
        @test manifest["instances"] == 1
        @test manifest["pairs"] == 2
        @test manifest["l1_instances"] == 1 && manifest["robust_instances"] == 0
        @test manifest["max_archive_file_bytes"] <= manifest["file_limit_bytes"] == 100_000_000
        @test manifest["total_archive_bytes"] == sum(i["archive_bytes"] for i in manifest["inputs"])
        @test !isabspath(only(manifest["inputs"])["path"])
        @test manifest == read_experiment_manifest(; root)
        forbidden(; kwargs...) = error("prepared input regenerated")
        @test prepare_experiment_inputs(; root, records=specs, instance_fn=forbidden) == manifest
        @test calls[] == 1
        record = only(manifest["inputs"])
        problem, starts = experiment_input(record; root)
        @test instance_hash(problem) == record["instance_hash"]
        @test start_hash.(starts) == record["start_hashes"]
        @test length(starts) == 2
        observed = Ref(0)
        loader(path) = (observed[] += 1; load_instance(path))
        @test experiment_input(record; root, load_fn=loader)[1].q == 2
        @test observed[] == 1
        changed = deepcopy(specs); changed[1]["starts"] = 1
        @test_throws ArgumentError prepare_experiment_inputs(; root, records=changed, instance_fn=forbidden)
        mktempdir() do moved
            cp(joinpath(root, "data"), joinpath(moved, "data"))
            moved_manifest = read_experiment_manifest(; root=moved)
            @test moved_manifest == manifest
            @test instance_hash(first(experiment_input(only(moved_manifest["inputs"]); root=moved))) ==
                record["instance_hash"]
        end
        blob = first(filter(f -> endswith(f["path"], ".f64le"), record["files"]))
        blob_path = joinpath(root, record["path"], blob["path"])
        saved = read(blob_path)
        open(blob_path, "r+") do io
            write(io, xor(saved[1], 0x01))
        end
        @test_throws ArgumentError read_experiment_manifest(; root)
        @test_throws ArgumentError experiment_input(record; root)
        write(blob_path, saved)
        rm(blob_path)
        @test_throws ArgumentError read_experiment_manifest(; root)
        @test_throws ArgumentError experiment_input(record; root)
        @test read_experiment_manifest(; root, verify=false) == manifest
    end
end

@testset "Benchmark robust preparation verifies existing archives" begin
    P = ProxGradCMOPHM
    mktempdir() do root
        spec = Dict{String,Any}("block" => "robust", "d" => 2, "q" => 20,
            "m" => 2, "h" => 1, "base_id" => 1, "starts" => 1)
        problem = generate_instance(; block=:robust, q=20, m=2, h=1, base_id=1)
        starts = generate_starts(problem; count=1)
        reference = "data/robust/fixture"
        directory = joinpath(root, reference)
        save_instance(directory, problem, starts)
        observed = Ref(0)
        robust_fn(config; root) = (observed[] += 1;
            (; problem, starts, record=(; path=reference), path=directory))
        forbidden(; kwargs...) = error("robust preparation used l1 generator")
        manifest = prepare_experiment_inputs(; root, records=[spec], robust_fn, instance_fn=forbidden)
        @test observed[] == 1
        @test manifest["robust_instances"] == 1 && manifest["l1_instances"] == 0
        @test manifest["pairs"] == 1
        @test first(experiment_input(only(manifest["inputs"]); root)).block == :robust
        @test prepare_experiment_inputs(; root, records=[spec], robust_fn, instance_fn=forbidden) == manifest
        @test observed[] == 1
    end
end

@testset "Benchmark preparation resumes archives and rejects changed manifests" begin
    P = ProxGradCMOPHM
    mktempdir() do root
        specs = [Dict{String,Any}("block" => "extension", "d" => 2, "q" => 2,
            "m" => 2, "base_id" => 1, "starts" => 1)]
        @test_throws ArgumentError read_experiment_manifest(; root)
        manifest = prepare_experiment_inputs(; root, records=specs)
        path = joinpath(root, "data", "benchmark", "manifest.json")
        rm(path)
        forbidden(; kwargs...) = error("existing archive regenerated")
        @test prepare_experiment_inputs(; root, records=specs, instance_fn=forbidden) == manifest
        changed = deepcopy(manifest); changed["pairs"] += 1
        write(path, P._canonical_json(changed))
        @test_throws ArgumentError read_experiment_manifest(; root)
        @test_throws ArgumentError prepare_experiment_inputs(; root, records=specs)
    end
    mktempdir() do root
        specs = [Dict{String,Any}("block" => "main", "d" => 2, "q" => 2,
            "m" => 2, "base_id" => 1, "starts" => 1)]
        @test_throws ArgumentError prepare_experiment_inputs(; root, records=specs, max_file_bytes=1)
        @test !isfile(joinpath(root, "data", "benchmark", "manifest.json"))
    end
end

@testset "Published input manifest retains its numerical identities" begin
    current=read_experiment_manifest()
    @test current["sha256"]=="01d244e72c9404b9e4bfdcf4aa104c54a3babd0e6c465838df5b6a7fcac27920"
    @test current["instances"]==276 && current["pairs"]==1740
    @test current["robust_instances"]==24 && current["l1_instances"]==252
    @test sum(length(r["files"]) for r in current["inputs"])==5634
    @test current["total_archive_bytes"]==18363928
    @test current["max_archive_file_bytes"]==441376
    @test Set(r["instance_key"] for r in current["inputs"])==Set(ProxGradCMOPHM._experiment_instance_key(s) for s in experiment_grid())
end
