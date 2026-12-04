using Test, LinearAlgebra
using ProxGradCMOPHM

@testset "SPD method interface" begin
    @test isdefined(ProxGradCMOPHM,:solve_spd)
    @test isdefined(ProxGradCMOPHM,:spd_settings)
end

if isdefined(ProxGradCMOPHM,:solve_spd)
# An exact-choice fixture for the outer rules. All these tests set lambda=0;
# the geometry and smooth components are evaluated by the production code.
function fixture_spd_direction(p,x,b,d;quadratic,ledger)
    M = ProxGradCMOPHM
    ledger.counts[:model_calls] += 1
    ledger.counts[:gradients] += p.m
    ledger.counts[:support_evals] += 2p.m
    G = M.spd_gradients(p,x)
    slopes = G' * Float64.(d)
    value = maximum(slopes) + (quadratic ? dot(d,d)/(2Float64(b)) : 0.)
    zz = fill((0.,0.),p.m)
    (;status=:local_candidate,threshold_eligible=true,value,upper=value,lower=value,
        value_lower=value,direction=d,gradients=G,omega=fill(1/p.m,p.m),precision=53,
        delta_bounds=[(v,v) for v in slopes],g_deltas=zz,base_g_bounds=zz,endpoint_g_bounds=zz)
end

@testset "All 16 SPD settings keep local assessments out of global fields" begin
    M = ProxGradCMOPHM
    I2 = Matrix{Float64}(I,2,2)
    p = M.SPDProblem(;Si=[I2,I2],lambda=zeros(2))
    x = M.spd_pack(I2)
    settings = M.spd_settings(p)
    @test [s.id for s in settings] == [[s["id"] for s in experiment_settings()];
        "cg_armijo";"cg_nonmonotone"]
    @test_throws ArgumentError M.solve_spd(p,x;setting=:bento_subgradient)
    @test_throws ArgumentError M.solve_spd(p,M.spd_pack(2.1I2))
    for s in settings
        calls = []
        tick = Ref(0.)
        function stationary(p,x,b;quadratic,assessment,warm_start,ledger,kwargs...)
            push!(calls,(Float64(b),quadratic,assessment,warm_start))
            tick[] += assessment ? 3. : 1.
            fixture_spd_direction(p,x,b,zeros(length(x));quadratic,ledger)
        end
        r = M.solve_spd(p,x;setting=s,model=stationary,clock=()->tick[],track=true)
        @test (s.id,r.flag,r.converged) == (s.id,:local_threshold_met,true)
        @test r.iterations == 0 && r.metrics[:final_local_measure] == 0
        @test all(isnothing(r.metrics[key]) for key in
            (:final_crit_lower,:final_crit_upper,:final_crit_beta))
        @test occursin("local",r.metrics[:final_crit_reason])
        @test r.metrics[:final_crit_source] == :unavailable
        @test only(r.history).values[:local_measure] == 0
        @test !haskey(only(r.history).values,:criticality)
        separate = s.method in (:lipschitz,:cg_armijo,:cg_nonmonotone)
        @test length(calls) == 1+separate
        @test first(calls)[2] == !(s.method in (:cg_armijo,:cg_nonmonotone))
        @test all(call->isnothing(call[4]),calls)
        @test r.metrics[:counters][:assessment_models] == separate
        @test r.metrics[:time_assess] == 3separate
        @test r.metrics[:primary_seconds] == 1.
        if s.method == :lipschitz
            @test r.metrics[:counters][:liu_matrix_norm_evals] == p.m
            @test r.metrics[:liu_l] ≈ 2.02
        end
    end
    function incomplete(p,x,b;quadratic,ledger,kwargs...)
        c = fixture_spd_direction(p,x,b,zeros(length(x));quadratic,ledger)
        merge(c,(value=eps(),upper=eps(),lower=eps(),threshold_eligible=false,))
    end
    r = M.solve_spd(p,x;model=incomplete)
    @test !r.converged && r.flag == :fail_inner_local
    @test isnothing(r.metrics[:final_local_measure])
    function rounded(p,x,b;kwargs...)
        merge(incomplete(p,x,b;kwargs...),(threshold_eligible=true,))
    end
    rounded_result = M.solve_spd(p,x;model=rounded)
    @test rounded_result.flag == :local_threshold_met
    @test rounded_result.metrics[:final_local_measure] == 0
    @test rounded_result.metrics[:final_local_value] == eps()
    # With the native local oracle, I minimizes each component of this
    # likelihood fixture. Starting here exercises the optimizer-to-result path.
    r = M.solve_spd(p,x;setting=:cg_armijo,time_limit=180.,inner_time_limit=90.)
    @test r.flag == :local_threshold_met && r.iterations == 0
    @test 0 <= r.metrics[:final_local_measure] <= 1e-6
    @test isnothing(r.metrics[:final_crit_upper])
end

@testset "SPD re-solves reuse same-point assessments and transport only accepted directions" begin
    M = ProxGradCMOPHM
    I2 = Matrix{Float64}(I,2,2)
    p = M.SPDProblem(;Si=[1.5I2,1.5I2],loss=:frobenius,lambda=zeros(2))
    x0 = M.spd_pack(1.6I2)
    calls = []
    function model(p,x,b;quadratic,assessment,warm_start,ledger,kwargs...)
        grad = M.spd_gradients(p,x)[:,1]
        direction = -(assessment ? .3 : Float64(b))*grad
        seed = isnothing(warm_start) ? nothing : warm_start()
        push!(calls,(;x=copy(x),b,direction,assessment,seed))
        fixture_spd_direction(p,x,b,direction;quadratic,ledger)
    end
    r = M.solve_spd(p,x0;model,setting=:parameter_fixed,maxiter=1,track=true,retain_path=true)
    @test r.flag == :fail_maxit && r.iterations == 1
    @test [(c.b,c.assessment) for c in calls] == [(1.,false),(.5,false),(1.,false)]
    @test all(c->isnothing(c.seed),calls[1:2])
    @test !isnothing(calls[3].seed) &&
        calls[3].seed ≈ M.spd_transport(calls[2].x,r.x,calls[2].direction)
    c = r.metrics[:counters]
    @test c[:accepted_trials] == c[:rejected_trials] == c[:rejected_models] == 1
    @test c[:rejected_model_grad_evals] == 2
    @test c[:assessment_reuses] == 1
    @test c[:assessment_models] == c[:assessment_skips] == 0
    @test r.metrics[:paths] == [x0,r.x]
    empty!(calls)
    capped = M.solve_spd(p,x0;model,setting=:lipschitz,maxcalls=1)
    @test capped.flag == :fail_maxsolves && capped.iterations == 0
    @test isnothing(capped.metrics[:final_local_measure])
    @test capped.metrics[:counters][:assessment_skips] == 0
    @test capped.metrics[:liu_l] ≈ 11.11
    empty!(calls)
    reduced = M.solve_spd(p,x0;model,setting=:explicit_n1_fixed,max_reductions=0)
    @test reduced.flag == :fail_linesearch && reduced.iterations == 0
    @test reduced.metrics[:counters][:f_evals_rejected] == 2
    @test reduced.metrics[:counters][:g_evals_rejected] == 0
end

@testset "SPD spectral update uses the transported weighted smooth pair" begin
    M = ProxGradCMOPHM
    p = M.SPDProblem(;Si=[[.9 .08;.08 .8],[.8 -.04;-.04 1.0]],lambda=zeros(2))
    x0 = M.spd_pack([1.4 .1;.1 1.3])
    omega = [.2,.8]
    seeds = []
    function model(p,x,b;quadratic,ledger,assessment,warm_start,kwargs...)
        push!(seeds,(;assessment,seed=isnothing(warm_start) ? nothing : warm_start()))
        d = -.1*(M.spd_gradients(p,x)*omega)
        merge(fixture_spd_direction(p,x,b,d;quadratic,ledger),(;omega))
    end
    r = M.solve_spd(p,x0;model,setting=:explicit_n0_spectral,maxiter=1,track=true)
    @test r.iterations == 1 && r.flag == :fail_maxit
    ss,sy = M.spd_spectral_pair(p,x0,r.x,M.spd_gradients(p,x0),M.spd_gradients(p,r.x),omega)
    @test only(r.history).values[:beta_next] ≈ ss/sy
    @test r.metrics[:counters][:outer_grad_evals] == 2
    @test r.metrics[:counters][:assessment_models] == 1
    @test [s.assessment for s in seeds] == [false,false,true]
    @test isnothing(seeds[1].seed)
    @test seeds[2].seed == seeds[3].seed
    @test seeds[3].seed ≈ M.spd_transport(x0,r.x,-.1*(M.spd_gradients(p,x0)*omega))
end
end
