@testset "Packaged robust input catalog and small archives" begin
    P = ProxGradCMOPHM
    root = pkgdir(P)
    records = load_robust_catalog(; root)
    expected = [(; block=:robust, d=2, q, m, h, base_id)
        for base_id in 0:3 for q in (20, 100) for m in (2, 3) for h in (1, 4)]
    @test length(records) == 32
    @test Set(record.configuration for record in records) == Set(expected)
    @test all(length(record.start_hashes) == 5 for record in records)
    @test !isfile(joinpath(root, "Artifacts.toml"))
    for record in records
        config = record.configuration
        @test record.path == "data/robust/small/$(record.instance_hash)"
        input = load_robust_input(config; root)
        @test instance_hash(input.problem) == record.instance_hash
        @test start_hash.(input.starts) == record.start_hashes
        @test input.problem.metadata["rho0"] == 100.0
        @test all(size(poly.H) == (config.h * config.q, config.q) for poly in input.problem.polytopes)
    end
    unsupported = merge(first(expected), (; q=1000))
    @test_throws ArgumentError("robust q=1000 input archives are no longer supported") load_robust_input(unsupported; root)
end
