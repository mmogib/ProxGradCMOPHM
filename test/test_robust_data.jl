import JSON, SHA

function tiny_robust_problem()
    base = generate_instance(; d=2, q=2, m=2)
    polytope = SupportPolytope([1.0 0.0; 0.0 1.0], [0.5, 0.25], [0.2, 0.1];
        radius=0.75, delta=[0.4, 0.4])
    metadata = merge(base.metadata, Dict("family" => "robust", "base_id" => 0,
        "source_base_id" => 0, "facet_factor" => 1, "rho0" => 100.0))
    return P2Problem(:robust, base.d, base.q, base.m, base.anchors,
        base.kappa, base.rho, base.centers, base.penalty, base.power,
        base.linear_s, base.power_a, base.loss, base.cauchy_c,
        metadata, [polytope, polytope])
end

@testset "Completed robust bases have durable preparation checkpoints" begin
    P = ProxGradCMOPHM
    config = (; block=:robust, d=2, q=2, m=2, h=1, base_id=0)
    identity = repeat("a", 64)
    record = RobustArchiveRecord(config, identity, "data/robust/small/$identity", [repeat("b", 64)])
    mktempdir() do root
        path = P._save_robust_catalog!(root, [record])
        @test only(load_robust_catalog(; root)).instance_hash == identity
        original = read(path)
        conflicting = RobustArchiveRecord(config, repeat("c", 64), record.path, record.start_hashes)
        @test_throws ArgumentError P._save_robust_catalog!(root, [conflicting])
        @test read(path) == original
        @test P._save_robust_catalog!(root, [record]) == path
        @test read(path) == original
    end
end

@testset "Robust data and portable archives" begin
    @testset "Pinned generation runtime and recorded provenance" begin
        @test isdefined(ProxGradCMOPHM, :_robust_preparation_runtime_guard)
        if isdefined(ProxGradCMOPHM, :_robust_preparation_runtime_guard)
            guard = ProxGradCMOPHM._robust_preparation_runtime_guard
            @test guard(; julia_version=v"1.10.12", julia_threads=1) === nothing
            @test_throws ArgumentError guard(; julia_version=v"1.10.11", julia_threads=1)
            @test_throws ArgumentError guard(; julia_version=v"1.10.12", julia_threads=2)
        end
    end
    @testset "Polytope bounds and weighted-l1 archives" begin
        @test isdefined(ProxGradCMOPHM, :SupportPolytope)
        if isdefined(ProxGradCMOPHM, :SupportPolytope)
            box = SupportPolytope(zeros(0, 2), [1.0, 2.0], Float64[])
            @test size(box.H) == (0, 2)
            @test box.radius == sqrt(5.0)
            @test_throws ArgumentError SupportPolytope(zeros(1, 3), [1.0, 2.0], [1.0])
            @test_throws ArgumentError SupportPolytope(zeros(1, 2), [1.0, -2.0], [1.0])
            @test_throws ArgumentError SupportPolytope(zeros(1, 2), [1.0, 2.0], [NaN])
            @test_throws ArgumentError SupportPolytope(zeros(1, 2), [1.0, 2.0], [1.0]; delta=[])
            archived, starts = load_instance("data/fixtures/tiny_v1")
            @test archived.polytopes === nothing
            @test instance_hash(archived) == JSON.parsefile(resolve_archive_path(
                "data/fixtures/tiny_v1/manifest.json"))["instance_hash"]
        end
    end

    @testset "Dedicated robust grid and facet seeds" begin
        @test isdefined(ProxGradCMOPHM, :robust_configurations)
        if isdefined(ProxGradCMOPHM, :robust_configurations)
            configs = robust_configurations()
            @test length(configs) == 12
            @test Set(c.q for c in configs) == Set((20, 100, 1000))
            @test Set(c.h for c in configs) == Set((1, 4))
            @test all(c -> c.base_id == 0 && c.block == :robust && c.d == 2, configs)
            @test length(p2_structures()) == 72
            @test_throws ArgumentError robust_configurations(; base_id=4)
            seed(h) = protocol_seed(; family=:robust, d=2, q=2, m=2,
                base_id=0, role=:polytopes, facet_factor=h)
            @test seed(1) != seed(4)
        end
    end

    @testset "Bounded actual robust generator fixture" begin
        first = generate_instance(; block=:robust, q=20, m=2, h=1, base_id=0)
        repeated = generate_instance(; block=:robust, q=20, m=2, h=1, base_id=0)
        other = generate_instance(; block=:robust, q=20, m=2, h=4, base_id=3)
        @test (first.d, first.q, first.m, first.metadata["rho0"]) == (2, 20, 2, 100.0)
        @test first.metadata["base_id"] == 0 && first.metadata["facet_factor"] == 1
        @test other.metadata["base_id"] == 3 && other.metadata["rho0"] == 100.0
        @test all(poly -> size(poly.H) == (20, 20), first.polytopes)
        @test all(poly -> size(poly.H) == (80, 20), other.polytopes)
        @test all(poly -> all(>(0), poly.box) && all(>(0), poly.slabs) &&
            all(>(0), poly.delta), first.polytopes)
        @test all(poly -> all(abs(norm(row) - 1) <= 1e-14 for row in eachrow(poly.H)), first.polytopes)
        @test instance_hash(first) == instance_hash(repeated)
        @test start_hash.(generate_starts(first)) == start_hash.(generate_starts(repeated))
        @test length(generate_starts(first)) == 5
    end

    if isdefined(ProxGradCMOPHM, :SupportPolytope)
        @testset "Robust bit preserving round trip and corruption guards" begin
            problem = tiny_robust_problem()
            starts = [ProductPoint([0.0, 0.0], [0.125, -0.25])]
            mktempdir() do dir
                path = save_instance(joinpath(dir, "instance"), problem, starts)
                loaded, loaded_starts = load_instance(path)
                @test instance_hash(loaded) == instance_hash(problem)
                @test start_hash.(loaded_starts) == start_hash.(starts)
                @test loaded.polytopes[1].H == problem.polytopes[1].H
                @test reinterpret(UInt64, loaded.polytopes[1].radius) ==
                    reinterpret(UInt64, problem.polytopes[1].radius)
                @test loaded.polytopes[1].delta == problem.polytopes[1].delta
                @test save_instance(path, problem, starts) == path
                manifest = JSON.parsefile(joinpath(path, "manifest.json"))
                @test haskey(manifest, "generation_provenance")
                if haskey(manifest, "generation_provenance")
                    provenance = manifest["generation_provenance"]
                    @test provenance["julia_version"] == "1.10.12"
                    @test provenance["generator_protocol"] == "proxgrad-hm-robust-data-v1"
                    @test provenance["manifest_sha256"] == bytes2hex(SHA.sha256(read(
                        joinpath(pkgdir(ProxGradCMOPHM), "Manifest.toml"))))
                    source_cleanup = merge(provenance, Dict("generator_source_sha256" => repeat("1", 64)))
                    @test save_instance(path, problem, starts; generation_provenance=source_cleanup) == path
                    changed_environment = merge(provenance, Dict("manifest_sha256" => repeat("0", 64)))
                    @test_throws ArgumentError save_instance(path, problem, starts;
                        generation_provenance=changed_environment)
                    broken = deepcopy(manifest)
                    broken["generation_provenance"]["manifest_sha256"] = repeat("0", 64)
                    write(joinpath(path, "manifest.json"), JSON.json(broken))
                    @test_throws ArgumentError load_instance(path)
                    write(joinpath(path, "manifest.json"), JSON.json(manifest))
                end
                blob = joinpath(path, "polytope_1_box.f64le")
                bytes = read(blob)
                bytes[1] = xor(bytes[1], 0x01)
                write(blob, bytes)
                @test_throws ArgumentError load_instance(path)
            end
            mktempdir() do dir
                path = save_instance(joinpath(dir, "instance"), problem, starts)
                manifest_path = joinpath(path, "manifest.json")
                manifest = JSON.parsefile(manifest_path)
                manifest["blobs"][1]["path"] = "../outside.f64le"
                write(manifest_path, JSON.json(manifest))
                @test_throws ArgumentError load_instance(path)
            end
        end
    end

    @testset "Checksummed catalog and portable archive lookup" begin
        @test isdefined(ProxGradCMOPHM, :RobustArchiveRecord)
        if isdefined(ProxGradCMOPHM, :RobustArchiveRecord)
            problem = tiny_robust_problem()
            config = (; block=:robust, d=2, q=2, m=2, h=1, base_id=0)
            starts = [ProductPoint([0.0, 0.0], [0.125, -0.25])]
            mktempdir() do root
                identity = instance_hash(problem)
                relative = "data/robust/local/$identity"
                save_instance(joinpath(root, relative), problem, starts)
                record = RobustArchiveRecord(config, identity, relative, start_hash.(starts))
                ProxGradCMOPHM._save_robust_catalog!(root, [record])
                initial_index = JSON.parsefile(joinpath(root, "data", "robust", "index.json"))
                @test haskey(initial_index, "generation_provenance")
                @test isdefined(ProxGradCMOPHM, :_robust_preparation_provenance)
                if isdefined(ProxGradCMOPHM, :_robust_preparation_provenance)
                    old_provenance = initial_index["generation_provenance"]
                    cleanup = merge(old_provenance, Dict("generator_source_sha256" => repeat("1", 64)))
                    selected = ProxGradCMOPHM._robust_preparation_provenance(root, cleanup)
                    @test selected == old_provenance
                    drift = merge(old_provenance, Dict("manifest_sha256" => repeat("0", 64)))
                    @test_throws ArgumentError ProxGradCMOPHM._robust_preparation_provenance(root, drift)
                end
                @test resolve_robust_archive(config; root) == normpath(joinpath(root, relative))
                @test isdefined(ProxGradCMOPHM, :load_robust_input)
                if isdefined(ProxGradCMOPHM, :load_robust_input)
                    input = ProxGradCMOPHM.load_robust_input(config; root)
                    @test input.path == normpath(joinpath(root, relative))
                    @test instance_hash(input.problem) == input.record.instance_hash == identity
                    @test start_hash.(input.starts) == start_hash.(starts)
                end
                @test load_robust_catalog(; root)[1].instance_hash == identity
                @test_throws ArgumentError RobustArchiveRecord(config, identity,
                    "../outside", start_hash.(starts))
                other = merge(config, (; q=3))
                mismatched = RobustArchiveRecord(other, identity, relative, start_hash.(starts))
                ProxGradCMOPHM._save_robust_catalog!(root, [mismatched])
                @test_throws ArgumentError resolve_robust_archive(other; root)
                index_path = joinpath(root, "data", "robust", "index.json")
                index = JSON.parsefile(index_path)
                index["records"][1]["path"] = "../outside"
                write(index_path, JSON.json(index))
                @test_throws ArgumentError load_robust_catalog(; root)
            end
        end
        @test_throws ArgumentError resolve_archive_path("../outside")
        @test_throws ArgumentError resolve_archive_path("artifact:robust_base_0/../outside")
    end
end
