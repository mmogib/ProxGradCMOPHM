@testset "Rate constants retain parameter dependence and gap qualifications" begin
    P=ProxGradCMOPHM
    problem=generate_instance(block=:main,d=2,q=2,m=2,base_id=0)
    point=first(generate_starts(problem;count=1))
    fixed=P.experiment_rate_constants(problem,point,P2Config(rate_mode=true,gap_abs=1e-10))
    spectral=P.experiment_rate_constants(problem,point,P2Config(rate_mode=true,gap_abs=1e-10,beta_rule=:spectral))
    @test fixed["rate_theory_applicable"]
    @test fixed["beta_upper"]==1.0 && spectral["beta_upper"]==1e4
    @test spectral["segment_radius"]>=fixed["segment_radius"]
    @test spectral["alpha_star"]<=fixed["alpha_star"]
    @test spectral["criticality_constant"]>=fixed["criticality_constant"]
    @test spectral["displacement_constant"]>=fixed["displacement_constant"]
    singular=generate_instance(block=:c1,d=2,q=2,m=2,p=1.5,variant=:return,base_id=0)
    singular_point=first(generate_starts(singular;count=1))
    constants=P.experiment_rate_constants(singular,singular_point,P2Config(rate_mode=true))
    @test !constants["rate_theory_applicable"] && !haskey(constants,"alpha_star")
    @test constants["energy_infimum_lower"]<=constants["energy_upper"]
end

@testset "Rate evidence retains finite-gap bands and excludes terminal points" begin
    P=ProxGradCMOPHM
    row=Dict("key"=>"rate","setting"=>"explicit_n0_fixed","phase"=>"rate",
        "status"=>"fail_maxsolves","gap_abs"=>1e-10,"gap_rel"=>.01)
    constants=Dict{String,Any}("energy_upper"=>10,"energy_infimum_lower"=>0,
        "eta_minimum"=>1//2,"m"=>2,"sigma"=>1//2,"beta_upper"=>1,
        "criticality_constant"=>80,"displacement_constant"=>13,
        "rate_theory_applicable"=>true,"quadratic_upper_applicable"=>true)
    models=[Dict("phase"=>"native","status"=>"certified","k"=>k,"beta"=>1,
        "lower"=>lower,"upper"=>lower+1//10,"gap"=>1//10)
        for (k,lower) in ((0,-1//1),(1,-1//2))]
    histories=[Dict("status"=>"accepted","k"=>k,"beta"=>1,"alpha"=>alpha,
        "eta"=>[eta,eta],"control_valid"=>true,"vnorm_bounds"=>[1//1,1//1])
        for (k,alpha,eta) in ((0,1//2,1//2),(1,1//4,1//4))]
    push!(histories,Dict("status"=>"terminal","k"=>2))
    evidence=P.experiment_rate_evidence_rows(row,histories;models,constants)
    @test length(evidence)==2
    @test evidence[2]["nonterminal_updates"]==2
    @test evidence[2]["gap_sum"]==1//5
    @test evidence[2]["minimum_alpha"]==1//4 && evidence[2]["minimum_eta"]==1//4
    @test evidence[2]["min_native_criticality_lower"]==2//5
    @test evidence[2]["min_native_criticality_upper"]==1//2
    @test evidence[1]["finite_gap_criticality_bound"]>=401//10
    @test evidence[2]["finite_gap_criticality_bound"]>=801//10
    @test evidence[2]["criticality_envelope"]>=40
    @test !evidence[2]["finite_audit_violation"]
    @test evidence[1]["exact_norm_lower"]<1<evidence[1]["exact_norm_upper"]
    @test evidence[2]["solver_status"]=="fail_maxsolves"
    outside=P.experiment_rate_evidence_rows(row,histories;models,
        constants=merge(constants,Dict("rate_theory_applicable"=>false)))
    @test !haskey(outside[1],"criticality_envelope")
    corrupt=deepcopy(histories);delete!(corrupt[1],"eta")
    unavailable=P.experiment_rate_evidence_rows(row,corrupt;models,constants)
    @test !haskey(unavailable[1],"finite_gap_criticality_bound")
    @test haskey(unavailable[1],"finite_audit_reason")
end
