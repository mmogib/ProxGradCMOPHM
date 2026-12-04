using Test
const PP=NumericsResults

@testset "Report labels describe paper methods rather than internal identifiers" begin
    @test PP.PAPER_LABELS["explicit_n3_fixed"]=="Algorithm 1, (N3), β=1"
    @test PP.PAPER_LABELS["explicit_n3_spectral"]=="Algorithm 1, (N3), spectral"
    @test PP.PAPER_LABELS["objective_n3_fixed"]=="Full-objective acceptance, (N3), β=1"
    @test PP.PAPER_LABELS["parameter_spectral"]=="Re-solve, spectral"
    @test isdefined(PP,:paper_group_label)
    if isdefined(PP,:paper_group_label)
        @test PP.paper_group_label("P2-C1")=="Problem 2 (C¹ variant)"
        @test PP.paper_group_label("P3 compact B")=="Problem 3: ball constraint"
        @test PP.paper_group_label("P4 (local threshold)")=="Problem 4 (local)"
        @test PP.PAPER_METRIC_LABELS["primary_seconds"]=="time (s)"
        @test occursin(raw"\beta",PP.paper_tex_label("explicit_n3_fixed"))
        @test occursin(raw"C^1",PP.paper_group_label("P2-C1";tex=true))
        @test !occursin("main",PP.paper_variant_label("P2","main"))
    end
end
