using Test
using ProxGradCMOPHM

@testset "Euclidean method settings" begin
    @test isdefined(ProxGradCMOPHM, :euclidean_settings)
    if isdefined(ProxGradCMOPHM, :euclidean_settings)
        settings = ProxGradCMOPHM.euclidean_settings()
        @test length(unique(s.id for s in settings)) == length(settings) == 22
        @test [s.id for s in settings[1:14]] == [s["id"] for s in experiment_settings()]
        @test Set(s.id for s in settings[15:end]) == Set(["cg_armijo", "cg_nonmonotone",
            "tanabe_armijo", "bello_explicit", "chen_average", "peng_max", "peng_average",
            "zhao_gumo"])
    end
end

# Checked independently of the native QP backend, so model choice and common
# assessment order remain observable even when both directions coincide.

# f(x)=2x², g=0. The exact QP step is -4βx. The unit and half
# steps both fail at x=1 for β=1, while the quarter step reaches zero.
struct EuclideanQuadraticFixture
    lower::Vector{Float64}
    upper::Vector{Float64}
    weights::Matrix{Float64}
end
const euclidean_quadratic_fixture = EuclideanQuadraticFixture([-8.], [8.], ones(1,1))

function ProxGradCMOPHM.euclidean_bounds(::EuclideanQuadraticFixture, x;
        bits=128, component=nothing, smooth=true, support=true)
    y = 2 * only(x)^2
    (; smooth=smooth ? [(y,y)] : [], support=support ? [(big"0.0",big"0.0")] : [])
end
ProxGradCMOPHM.euclidean_gradients(::EuclideanQuadraticFixture,x) = reshape([4only(x)],1,1)
ProxGradCMOPHM.euclidean_lipschitz(::EuclideanQuadraticFixture) = 4.

function fixture_euclidean_model(problem, x, beta; quadratic=true, ledger, kwargs...)
    ledger.counts[:model_calls] = get(ledger.counts,:model_calls,0) + 1
    a = only(x)
    d = quadratic ? clamp(-4a*beta, -8-a, 8-a) : (a > 0 ? -8-a : a < 0 ? 8-a : zero(a))
    slope = 4a*d
    value = quadratic ? slope + d^2/(2beta) : slope
    z = zero(value)
    (; status=:certified, beta, direction=[d], omega=[1//1], lower=value, upper=value,
        value_lower=value, delta_bounds=[(slope,slope)], deltas=[slope], g_deltas=[(z,z)],
        endpoint_g_bounds=[(z,z)], base_g_bounds=[(z,z)], gradients=reshape([4a],1,1),
        precision=128, elapsed=0.)
end

@testset "Euclidean fixed-direction and re-solve work" begin
    for (id,rejected,grejected,models) in [("explicit_n0_fixed",2,0,2),
            ("objective_n3_fixed",2,1,2), ("parameter_fixed",2,0,4)]
        callbacks = []
        r = ProxGradCMOPHM.solve_euclidean(euclidean_quadratic_fixture, [1.];
            setting=id, model=fixture_euclidean_model, track=true,
            callback=(k,c,limit)->push!(callbacks,k))
        @test r.flag == :success
        @test r.iterations == 1
        @test r.x == [0.]
        @test callbacks == [0]
        c = r.metrics[:counters]
        @test c[:native_models] == models
        @test c[:f_evals_rejected] == rejected
        @test c[:g_evals_rejected] == grejected
        @test c[:f_evals_accepted] == 1
        @test r.metrics[:final_crit_upper] == 0
        @test r.metrics[:final_f] == [0.]
    end
end

@testset "Euclidean caps and final point evidence" begin
    for (caps,flag) in [((max_reductions=1,),:fail_linesearch),
                        ((maxiter=0,),:fail_maxit)]
        r = ProxGradCMOPHM.solve_euclidean(euclidean_quadratic_fixture,[1.];
            model=fixture_euclidean_model,caps...)
        @test r.flag == flag
        @test !r.converged
        @test r.x == [1.]
        @test r.metrics[:final_crit_upper] == 8
    end
    function fail_after_update(p,x,b;kwargs...)
        iszero(only(x)) && throw(ProxGradCMOPHM.ModelBudgetError(:fail_time,"fixture deadline"))
        fixture_euclidean_model(p,x,b;kwargs...)
    end
    r = ProxGradCMOPHM.solve_euclidean(euclidean_quadratic_fixture,[1.];model=fail_after_update)
    @test r.flag == :fail_time
    @test r.iterations == 1
    @test r.x == [0.]
    @test r.metrics[:final_crit_upper] === nothing
    @test r.metrics[:final_f] == [0.]
end

@testset "Euclidean method models and accepted steps" begin
    for s in ProxGradCMOPHM.euclidean_settings()
        models = []
        function recording_model(p,x,b;quadratic,kwargs...)
            push!(models,(b,quadratic))
            fixture_euclidean_model(p,x,b;quadratic,kwargs...)
        end
        r = ProxGradCMOPHM.solve_euclidean(euclidean_quadratic_fixture,[1.];
            setting=s,model=recording_model,track=true,maxiter=1)
        @test r.flag in (:success,:fail_maxit)
        @test r.iterations == 1
        @test r.metrics[:final_crit_lower] <= r.metrics[:final_crit_upper]
        expected_beta = s.method == :chen_average ? 1//5 :
            s.method == :lipschitz ? inv(ProxGradCMOPHM._exact_rational(r.metrics[:liu_l])) : 1
        lp = s.method in (:cg_armijo,:cg_nonmonotone)
        @test first(models) == (expected_beta,!lp)
        if lp
            @test models[2] == (1,true)
            @test r.metrics[:counters][:assessment_models] == 2
            @test r.history[1].values[:alpha] == .125
        elseif s.method == :chen_average || s.method == :lipschitz
            @test r.history[1].values[:alpha] == 1.
        elseif s.method in (:parameter,:regularization)
            @test r.history[1].values[:beta] == .25
            @test r.metrics[:counters][:rejected_models] == 2
        else
            @test r.history[1].values[:alpha] == .25
            s.beta_rule == :spectral && @test r.history[1].values[:beta_next] == .25
        end
    end
end

@testset "Euclidean reference types, safeguards, and window length" begin
    M = ProxGradCMOPHM
    C(x) = M.IA.interval(BigFloat,x)
    initial() = (;f=[C(8)],g=[C(0)],F=[C(8)],nu=[C(0)],reference=[C(8)],
        weight=C(1),window=[[C(8)]])
    step(state,control,f) = M._euclidean_reference(state,(;control),[C(f)],[C(0)],1.,[C(0)])
    @test M.IA.mid(only(step(initial(),:gumo,2).reference)) == 5
    avg = only(step(initial(),:average,2).reference)
    @test Float64(M.IA.mid(avg)) ≈ (.85*8+2)/1.85
    n1 = only(step(initial(),:N1,2).nu)
    @test Float64(M.IA.mid(n1)) ≈ .85*(8-2)
    window = initial()
    for f in 7:-1:3
        window = step(window,:window,f)
    end
    @test length(window.window) == 5
    @test M.IA.mid(only(window.reference)) == 7
    @test M._euclidean_interpolate(1.,C(2),C(18),C(-16)) == .25
    @test M._euclidean_interpolate(1.,C(2),C(18),C(1)) == .5
    @test M._euclidean_interpolate(1.,C(2),C(200),C(-1)) == .5
end

@testset "Euclidean relative gap, common assessment, and accounting" begin
    for start in (.0001,.002)
        tick = Ref(0.)
        refined = Ref(0)
        function gap_model(p,x,b;quadratic,kwargs...)
            tick[] += b==1 ? 3. : 2.
            c = fixture_euclidean_model(p,x,b;quadratic,kwargs...)
            b==1 ? c : merge(c,(lower=c.upper-big"8e-8",))
        end
        function gap_refine(c;gap_rel)
            refined[] += 1
            tick[] += 1.
            @test gap_rel == .01
            merge(c,(lower=c.upper,))
        end
        r = ProxGradCMOPHM.solve_euclidean(euclidean_quadratic_fixture,[start];
            setting=:chen_average,model=gap_model,refine=gap_refine,clock=()->tick[],maxiter=1)
        @test r.metrics[:inclusive_seconds] == tick[]
        @test r.metrics[:primary_seconds] == tick[] - 3*r.metrics[:counters][:assessment_models]
        if start == .0001
            @test r.flag == :success
            @test refined[] == 0
            @test r.iterations == 0
        else
            @test r.flag == :fail_maxit
            @test refined[] == 1
            @test r.metrics[:counters][:assessment_skips] == 1
        end
    end
    r = ProxGradCMOPHM.solve_euclidean(euclidean_quadratic_fixture,[1.];setting=:cg_armijo,
        model=fixture_euclidean_model,maxcalls=1)
    @test r.flag == :fail_maxsolves
    @test r.metrics[:counters][:native_models] == 1
    @test r.metrics[:counters][:assessment_models] == 0
    @test isnothing(r.metrics[:final_crit_upper])
    r = ProxGradCMOPHM.solve_euclidean(euclidean_quadratic_fixture,[1.];
        model=fixture_euclidean_model,maxcalls=1)
    @test r.flag == :fail_maxsolves
    @test r.x == [1.]
    @test r.metrics[:counters][:accepted_trials] == 0
    @test r.metrics[:final_crit_upper] == 8
end

@testset "Euclidean methods share an original-data oracle" begin
    M = ProxGradCMOPHM
    p = M.euclidean_warmup_problem()
    for s in M.euclidean_settings()
        r = M.solve_euclidean(p,[-1.5,.5];setting=s,maxiter=1,time_limit=180.,inner_time_limit=120.)
        @test (s.id,r.flag,r.metrics[:reason]) ==
            (s.id,r.converged ? :success : :fail_maxit,r.metrics[:reason])
        @test 0 <= r.iterations <= 1
        @test all(p.lower .<= r.x .<= p.upper)
        @test r.metrics[:counters][:native_models] >= 1
        c = r.metrics[:counters]
        @test c[:model_solves] == c[:native_models]
        @test c[:model_calls] >= c[:model_solves] + c[:assessment_models]
        @test r.metrics[:inclusive_seconds] >= r.metrics[:primary_seconds] >= 0
        if s.method == :lipschitz
            @test c[:f_evals] == 0
            @test isnothing(r.metrics[:final_f])
            @test occursin("observer",r.metrics[:final_f_reason])
        else
            @test isapprox(r.metrics[:final_f],Float64.(M.euclidean_values(p,r.x));rtol=1e-10,atol=1e-10)
        end
        if r.converged
            @test r.metrics[:final_crit_upper] <= 1e-6
            @test r.metrics[:final_crit_source] in (:native_beta_one,:assessment_beta_one)
        end
    end
end

struct EuclideanBelloFixture
    lower::Vector{Float64}
    upper::Vector{Float64}
    weights::Matrix{Float64}
end

function ProxGradCMOPHM.euclidean_bounds(p::EuclideanBelloFixture,x;
        bits=128,component=nothing,smooth=true,support=true)
    a = only(x)
    vals = [-a, -2a+4a^2]
    indices = component === nothing ? eachindex(vals) : component:component
    (;smooth=smooth ? [(vals[j],vals[j]) for j in indices] : [],
        support=support ? [(zero(a),zero(a)) for j in indices] : [])
end

@testset "Bello-Cruz full-objective rejection enters all-smooth backtracking" begin
    p = EuclideanBelloFixture([-2.],[2.],[1. 0.;0. 1.])
    function bello_model(p,x,b;ledger,kwargs...)
        ledger.counts[:model_calls] += 1
        a = only(x)
        z = zero(a)
        slopes = [-one(a),-2one(a)]
        # The second call just provides a terminal-at-cap certificate.
        (;status=:certified,beta=b,direction=[one(a)],omega=[1//1,0//1],
            lower=big"-.5",upper=big"-.5",value_lower=big"-.5",
            deltas=slopes,delta_bounds=[(d,d) for d in slopes],
            g_deltas=fill((z,z),2),base_g_bounds=fill((z,z),2),
            endpoint_g_bounds=fill((z,z),2),gradients=reshape(slopes,1,2),
            precision=128,elapsed=0.)
    end
    r = ProxGradCMOPHM.solve_euclidean(p,[0.];setting=:bello_explicit,model=bello_model,maxiter=1)
    @test r.flag == :fail_maxit
    @test r.x == [.125]
    @test r.metrics[:counters][:f_evals_rejected] == 4
    @test r.metrics[:counters][:g_evals_rejected] == 0
    @test r.metrics[:counters][:g_evals_accepted] == 2
end

struct EuclideanReplayFixture
    lower::Vector{Float64}
    upper::Vector{Float64}
    weights::Matrix{Float64}
    clock::Base.RefValue{Float64}
    late::Bool
end
function ProxGradCMOPHM.euclidean_bounds(p::EuclideanReplayFixture,x;bits=128,
        component=nothing,smooth=true,support=true)
    if p.late
        iszero(only(x)) && support && (p.clock[] = 120.)
        return ProxGradCMOPHM.euclidean_bounds(euclidean_quadratic_fixture,x;
            bits,component,smooth,support)
    end
    a = only(x)
    f = iszero(a) ? 4 : isone(a) ? 0 : 1.5
    width = iszero(a) && bits <= 256 ? 1 : 0
    (;smooth=smooth ? [(BigFloat(f-width),BigFloat(f+width))] : [],
        support=support ? [(zero(a),zero(a))] : [])
end

@testset "A late trial retains its work without an accepted update" begin
    tick = Ref(0.)
    p = EuclideanReplayFixture([-8.],[8.],ones(1,1),tick,true)
    r = ProxGradCMOPHM.solve_euclidean(p,[1.];model=fixture_euclidean_model,clock=()->tick[])
    @test r.flag == :fail_time
    @test r.iterations == 0 && r.x == [1.]
    c = r.metrics[:counters]
    @test c[:accepted_trials] == c[:f_evals_accepted] == c[:g_evals_accepted] == 0
    @test c[:f_evals] == 4 && c[:outer_support_evals] == 1
    @test c[:f_evals_rejected] == 2
end

@testset "A higher-precision trial narrows its historical average reference" begin
    p = EuclideanReplayFixture([-8.],[8.],ones(1,1),Ref(0.),false)
    function replay_model(p,x,b;ledger,kwargs...)
        ledger.counts[:model_calls] += 1
        d = only(x) == 2 ? 0 : 1
        slope = BigFloat(-d)
        value = slope/2
        z = zero(value)
        (;status=:certified,beta=b,direction=[BigFloat(d)],omega=[1//1],
            lower=value,upper=value,value_lower=value,deltas=[slope],delta_bounds=[(slope,slope)],
            g_deltas=[(z,z)],base_g_bounds=[(z,z)],endpoint_g_bounds=[(z,z)],
            gradients=reshape([slope],1,1),precision=128)
    end
    r = ProxGradCMOPHM.solve_euclidean(p,[0.];setting=:explicit_n3_fixed,
        model=replay_model,direction_bounds=(c;bits)->merge(c,(;precision=bits)),max_precision=512)
    @test r.flag == :success
    @test r.iterations == 2 && r.x == [2.]
    c = r.metrics[:counters]
    @test c[:reference_f_evals] >= 2 && c[:reference_g_evals] >= 2
    @test c[:accepted_trials] == 2 && c[:rejected_trials] == 0
    @test c[:g_evals_rejected] == 0

    # The native solver may already have exhausted its precision ladder
    # while the accepted reference still contains its original 256-bit data.
    max_precision_model(args...;kw...) = merge(replay_model(args...;kw...),(precision=512,))
    calls = Ref(0)
    function unused_refinement(cert;bits)
        calls[] += 1
        merge(cert,(;precision=bits))
    end
    terminal = ProxGradCMOPHM.solve_euclidean(p,[0.];setting=:explicit_n3_fixed,
        model=max_precision_model,direction_bounds=unused_refinement,max_precision=512)
    @test terminal.flag == :success && terminal.x == [2.]
    @test calls[] == 0
    @test terminal.metrics[:counters][:reference_f_evals] == 2
end

@testset "Precision replay retains N1 full endpoints and bounds the window" begin
    M = ProxGradCMOPHM
    p = M.euclidean_warmup_problem()
    a,b,c,full = (BigFloat[x,0] for x in (-1,.5,1,2))
    h = M._EuclideanReferenceHistory(a)
    M._euclidean_remember_step!(h,:N1,b,.5,full)
    M._euclidean_remember_step!(h,:N1,c,1.,nothing)
    ledger = M.EuclideanLedger()
    ref = M._euclidean_replay_reference(p,h,(control=:N1,),2,512,ledger)
    f(x) = M.euclidean_smooth(p,x)
    g(x) = M.euclidean_support(p,x)
    first_nu = .85*(f(a)-f(b)-.5*(g(full)-g(a)))
    expected = .85*(first_nu+f(b)-f(c)-(g(c)-g(b)))
    @test M._euclidean_midpoints(ref.nu) ≈ Float64.(expected)
    work = copy(ledger.counts)
    @test M._euclidean_replay_reference(p,h,(control=:N1,),2,512,ledger) === ref
    @test ledger.counts == work
    for (control,keep) in ((:N0,1),(:N2,5))
        hist = M._EuclideanReferenceHistory(a)
        for i in 1:10
            M._euclidean_remember_step!(hist,control,BigFloat[i/10,0],1.,nothing)
        end
        @test length(hist.points) == keep
        @test isempty(hist.n1_steps)
        r = M._euclidean_replay_reference(p,hist,(;control),10,512,ledger)
        Fs = [f(point)+g(point) for point in hist.points]
        @test M._euclidean_midpoints(r.reference) ≈ Float64.(reduce((u,v)->max.(u,v),Fs))
    end
end
