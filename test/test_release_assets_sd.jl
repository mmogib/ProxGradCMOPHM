using Test

isdefined(@__MODULE__, :SDFront) || include(joinpath(@__DIR__, "..", "analysis", "SDFront.jl"))

@testset "Released SD reference certificates" begin
    assets = get(ENV, "PROXGRAD_RELEASE_ASSET_DIR", joinpath(@__DIR__, "..", "results"))
    database = joinpath(assets, "numerics.sqlite")
    cache = joinpath(assets, "sd_front.sqlite")
    front_path = joinpath(assets, "front.json")
    @test all(isfile, (database, cache, front_path))
    @test all(!isfile(path * suffix) for path in (database, cache) for suffix in ("-wal", "-shm", "-journal"))
    before = Dict(path => SDFront._front_file_sha256(path) for path in (database, cache, front_path))
    source = SDFront.load_sd_source(database)
    db = SDFront.NR.readonly_db(cache)
    try
        row = SDFront.NR.query_one(db, "SELECT identity_json,identity_sha256 FROM metadata WHERE singleton=1")
        identity = SDFront.JSON.parse(row["identity_json"])
        @test row["identity_json"] == SDFront._front_canonical(identity)
        @test row["identity_sha256"] == SDFront._front_digest(identity)
        for key in ("source_instance", "source_inventory", "source_inventory_sha256")
            @test identity[key] == source[key]
        end
        @test length(source["source_inventory"]) == 2300
        configuration = identity["configuration"]
        gap_abs = SDFront.read_exact(configuration["gap_abs"])
        saved = SDFront._front_audit_saved_requests(db, source["problem"], gap_abs, SDFront.verify_certificate)
        @test length(saved) == 3359
        @test SDFront.NR.query_one(db, "SELECT count(*) AS n FROM failures")["n"] == 0
        @test SDFront.NR.query_one(db, "SELECT count(*) AS n FROM metadata_history")["n"] == 0
        current = SDFront._front_config(configuration["target_points"], configuration["max_points"],
            Float64(gap_abs), Float64(SDFront.read_exact(configuration["time_limit"])))
        @test configuration == current
        front = SDFront.JSON.parsefile(front_path)
        @test front["complete"]
        @test front["configuration"] == configuration
        @test front["identity_sha256"] == row["identity_sha256"]
        @test front["source_instance"] == source["source_instance"]
        @test front["source_inventory_sha256"] == source["source_inventory_sha256"]
        @test front["certificate_count"] == length(saved)
        @test front["successful_source_points"] == length(source["source_inventory"])
        @test front["front_count"] == length(front["points"]) == length(front["point_bounds"]) == 2806
        @test front["source_database_sha256_before"] == before[database]
        @test front["source_database_sha256_after"] == before[database]
    finally
        SDFront.DBInterface.close!(db)
    end
    @test all(SDFront._front_file_sha256(path) == digest for (path, digest) in before)
    @test all(!isfile(path * suffix) for path in (database, cache) for suffix in ("-wal", "-shm", "-journal"))
end
