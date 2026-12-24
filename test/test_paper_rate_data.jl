using Test
const PRD=NumericsResults

    function publication_trace(id,block,updates;setting="explicit_n0_fixed")
        [Dict{String,Any}("run_id"=>id,"block"=>block,"instance_key"=>string(id),
            "start_id"=>1,"setting"=>setting,"parameters"=>Dict("d"=>2,"q"=>20,"m"=>2),
            "k"=>k,"sequence"=>k,"status"=>k==updates ? "terminal" : "accepted",
            "reference_upper"=>1/(k+1),"native_upper"=>1/(k+1),
            "vnorm_upper"=>k==updates ? nothing : 1/(k+1)) for k=0:updates]
    end
    @testset "Supplementary Material Figure S2 selects a complete longer fixed N0 trace" begin
        traces=vcat(publication_trace(1,"main",4),publication_trace(2,"main",23),
            publication_trace(3,"main",33),publication_trace(4,"c1",8),
            publication_trace(5,"main",25;setting="explicit_n3_spectral"))
        original=deepcopy(traces)
        curves=PRD.paper_rate_curves(traces)
        @test getindex.(curves,"run_id")==[2,4]
        @test last(curves[1]["k"])==23
        @test traces==original
        @test_throws ArgumentError PRD.paper_rate_curves(vcat(publication_trace(1,"main",4),publication_trace(4,"c1",8)))
    end
