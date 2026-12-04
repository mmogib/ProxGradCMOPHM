using SHA, JSON, Random, StableRNGs

struct ZeroConstructionRNG <: AbstractRNG end
Random.randn(::ZeroConstructionRNG, dims::Int...) = zeros(dims...)
mutable struct RecoveringConstructionRNG <: AbstractRNG
    failures::Int
    inner::StableRNGs.StableRNG
end
function Random.randn(rng::RecoveringConstructionRNG, dims::Int...)
    if rng.failures > 0
        rng.failures -= 1
        return zeros(dims...)
    end
    return randn(rng.inner, dims...)
end

@testset "Bounded construction retries are recorded" begin
    log = Dict{String,Int}()
    direction = ProxGradCMOPHM._random_direction(
        RecoveringConstructionRNG(2, StableRNGs.StableRNG(1)), 2;
        regeneration_log=log, role=:direction)
    @test norm(direction) ≈ 1
    @test log["direction"] == 2
    rotation = ProxGradCMOPHM._random_rotation(
        RecoveringConstructionRNG(1, StableRNGs.StableRNG(2)), 3;
        regeneration_log=log, role=:rotation)
    @test rotation' * rotation ≈ I
    @test log["rotation"] == 1
    @test_throws ErrorException ProxGradCMOPHM._random_direction(
        ZeroConstructionRNG(), 2; regeneration_log=log, role=:bad_direction)
    @test log["bad_direction"] == 100
    @test_throws ErrorException ProxGradCMOPHM._random_rotation(
        ZeroConstructionRNG(), 2; regeneration_log=log, role=:bad_rotation)
    @test log["bad_rotation"] == 100
    p = generate_instance()
    start_log = Dict{String,Int}()
    generate_starts(p; count=2, regeneration_log=start_log)
    @test haskey(p.metadata, "regeneration_counts")
    @test length(start_log) == 4
    @test all(iszero, values(start_log))
end

@testset "Protocol seeds and paired P2 instances" begin
    canonical = "protocol=proxgrad-hm-protocol-v1\nmaster=20261030\nfamily=main\nd=2\nq=2\nm=2\npattern=-\nfacet_factor=-\nbase_id=1\nrole=anchors\nstart_id=0\n"
    digest = sha256(codeunits(canonical))
    expected_seed = sum(UInt64(digest[k]) << (8(k - 1)) for k in 1:8)
    @test protocol_seed(family=:main, d=2, q=2, m=2, base_id=1,
                        role=:anchors) == expected_seed
    p1 = generate_instance(base_id=1)
    p2 = generate_instance(base_id=1)
    @test p1.anchors == p2.anchors
    @test p1.centers == p2.centers
    @test p1.kappa == p2.kappa
    @test all(size(a) == (2, 3) for a in p1.anchors)
    for anchors in p1.anchors
        tangent = hcat([asinh(norm(s)) / norm(s) .* s for s in eachcol(anchors)]...)
        center = vec(sum(tangent; dims=2)) / 3
        simplex = tangent .- center
        radius = norm(simplex[:, 1])
        @test 0.25 <= norm(center) <= 1.0
        @test 0.25 <= radius <= 0.75
        @test simplex' * simplex / radius^2 ≈ [1.0 -0.5 -0.5; -0.5 1.0 -0.5; -0.5 -0.5 1.0]
    end
    @test size(p1.kappa) == (3, 2)
    @test vec(sum(p1.kappa; dims=1)) ≈ ones(2)
    @test all(0.8 .<= p1.rho .<= 1.2)
    @test length(instance_hash(p1)) == 64
    @test instance_hash(p1) == instance_hash(p2)
    @test length(generate_starts(p1)) == 10
    @test all(0.5 <= asinh(norm(x.s)) <= 2.0 && 1.0 <= norm(x.z) <= 3.0
              for x in generate_starts(p1))
    @test [start_hash(x) for x in generate_starts(p1)] ==
          [start_hash(x) for x in generate_starts(p2)]
    @test instance_hash(generate_instance(base_id=2)) != instance_hash(p1)
    @test all(8.0 .<= generate_instance(base_id=3).rho .<= 12.0)
    @test all(80.0 .<= generate_instance(base_id=5).rho .<= 120.0)
    @test_throws ArgumentError generate_instance(d=0)
    @test_throws ArgumentError generate_instance(base_id=7)
    @test_throws ArgumentError generate_instance(block=:robust,q=2)
end

@testset "Problem 2 has exactly the prescribed structural configurations" begin
    configs = p2_structures()
    @test length(configs) == 72
    @test [count(x -> x.block == block, configs) for block in
           (:main, :extension, :c1, :cauchy)] == [12, 8, 36, 16]
    @test all(x.base_id == 0 for x in configs)
    @test all(x.d == 2 && x.q in (2, 20, 100, 1000) && x.m in (2, 3, 5)
              for x in configs if x.block == :main)
    @test all(x.p in (1.25, 1.5, 1.75) && x.variant in (:exit, :return)
              for x in configs if x.block == :c1)
    @test all(x.c in (0.25, 1.0) for x in configs if x.block == :cauchy)
end

@testset "C1 and Cauchy pairs preserve base data" begin
    a = generate_instance(block=:c1, base_id=2, p=1.25, variant=:exit)
    b = generate_instance(block=:c1, base_id=2, p=1.75, variant=:return)
    main = generate_instance(block=:main, base_id=3)
    @test a.anchors == b.anchors == main.anchors
    @test a.kappa == b.kappa == main.kappa
    @test a.rho == b.rho == main.rho
    @test a.penalty == b.penalty
    @test a.centers[1, :] == zeros(2)
    @test b.centers[1, 1] == Rational{BigInt}(b.linear_s) / Rational{BigInt}(b.rho[1])
    @test b.centers[1, 2] == 0
    @test a.penalty[1, :] == fill(0.1sqrt(10 / 2), 2)
    @test a.linear_s == 2a.penalty[1, 1]
    @test a.power_a == 1.0
    sa, sb = generate_starts(a), generate_starts(b)
    @test length(sa) == 5
    @test [start_hash(x) for x in sa] == [start_hash(x) for x in sb]
    @test all(x.z[1] == 0 for x in sa)
    @test a.power == 1.25 && b.power == 1.75
    c1 = generate_instance(block=:cauchy, base_id=1, c=0.5)
    c2 = generate_instance(block=:cauchy, base_id=1, c=2.0)
    @test c1.loss == :cauchy
    @test c1.anchors == c2.anchors
    @test c1.centers == c2.centers
    @test [start_hash(x) for x in generate_starts(c1)] ==
          [start_hash(x) for x in generate_starts(c2)]
    @test_throws ArgumentError generate_instance(block=:c1, p=2.0)
    @test_throws ArgumentError generate_instance(block=:cauchy, c=0.0)
end

@testset "Versioned archive exact round trip and checksum rejection" begin
    mktempdir() do dir
        path = joinpath(dir, "tiny")
        p = generate_instance(block=:c1, base_id=1, variant=:return)
        starts = generate_starts(p; count=2)
        log = Dict{String,Int}()
        starts = generate_starts(p; count=2, regeneration_log=log)
        save_instance(path, p, starts; start_regenerations=log)
        loaded, initial = load_instance(path)
        @test instance_hash(loaded) == instance_hash(p)
        @test loaded.centers == p.centers
        @test loaded.anchors == p.anchors
        @test [start_hash(x) for x in initial] == [start_hash(x) for x in starts]
        manifest = JSON.parsefile(joinpath(path, "manifest.json"))
        @test manifest["format"] == "proxgrad-hm-instance"
        @test manifest["version"] == 1
        @test manifest["encoding"] == "float64-little-endian"
        @test length(manifest["blobs"]) > 0
        @test manifest["start_regenerations"] == log
        blob = first(manifest["blobs"])
        @test length(blob["sha256"]) == 64
        open(joinpath(path, blob["path"]), "r+") do io
            byte = read(io, UInt8)
            seekstart(io)
            write(io, byte ⊻ 0x01)
        end
        @test_throws ArgumentError load_instance(path)
        @test isabspath(resolve_archive_path("data/fixtures/tiny"))
    end
end

@testset "Archive collision, dimension, and path validation" begin
    mktempdir() do dir
        p = generate_instance()
        starts = generate_starts(p; count=1)
        path = joinpath(dir, "valid")
        save_instance(path, p, starts)
        @test_throws ArgumentError save_instance(path, generate_instance(base_id=1), starts)
        @test_throws ArgumentError save_instance(joinpath(dir, "bad_start"), p,
            [ProductPoint(zeros(3), zeros(2))])
        @test_throws ArgumentError resolve_archive_path("../outside_archive")
        manifest_path = joinpath(path, "manifest.json")
        original = JSON.parsefile(manifest_path)
        changed = deepcopy(original)
        first(changed["blobs"])["shape"] = [1]
        write(manifest_path, JSON.json(changed))
        @test_throws ArgumentError load_instance(path)
        changed = deepcopy(original)
        first(changed["blobs"])["shape"] = [typemax(Int), typemax(Int)]
        write(manifest_path, JSON.json(changed))
        @test_throws ArgumentError load_instance(path)
        changed = deepcopy(original)
        first(changed["blobs"])["path"] = "../escape.f64le"
        write(manifest_path, JSON.json(changed))
        @test_throws ArgumentError load_instance(path)
    end
end

@testset "Small committed archive fixture" begin
    fixture = joinpath(@__DIR__, "..", "data", "fixtures", "tiny_v1")
    if haskey(ENV, "PROXGRAD_TEST_FIXTURE_OUTPUT")
        output = abspath(ENV["PROXGRAD_TEST_FIXTURE_OUTPUT"])
        relative = relpath(output, tempdir())
        !isabspath(relative) && first(splitpath(relative)) != ".." ||
            error("test fixture output must stay under the temporary directory")
        p = generate_instance(block=:c1, base_id=0, variant=:return)
        log = Dict{String,Int}()
        starts = generate_starts(p; count=1, regeneration_log=log)
        save_instance(output, p, starts; start_regenerations=log)
        println("Test-generated fixture: ", output)
        fixture = output
    end
    p, starts = load_instance(fixture)
    @test p.block == :c1
    @test length(starts) == 1
    @test p.centers[1, 1] == Rational{BigInt}(p.linear_s) / Rational{BigInt}(p.rho[1])
end
