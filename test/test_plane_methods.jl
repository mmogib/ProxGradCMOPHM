using Test, LinearAlgebra
using ProxGradCMOPHM

@testset "Hyperbolic plane method interface" begin
    @test isdefined(ProxGradCMOPHM,:solve_plane)
    @test isdefined(ProxGradCMOPHM,:plane_settings)
end

if isdefined(ProxGradCMOPHM,:solve_plane)
@testset "Hyperbolic method eligibility" begin
    M = ProxGradCMOPHM
    common = [s["id"] for s in experiment_settings()]
    for pattern in ("DC","DH","DB","CH","CB","HB","DCH","DCB","DHB","CHB")
        p = M.plane_instance(pattern,:squared,1)
        ids = [s.id for s in M.plane_settings(p)]
        @test ids[1:14] == common
        expected = occursin('B',pattern) ? ["cg_armijo","cg_nonmonotone"] :
            pattern == "DC" ? ["bento_subgradient"] : String[]
        @test ids[15:end] == expected
        if !occursin('B',pattern)
            @test_throws ArgumentError M.solve_plane(p,zeros(2);setting="cg_armijo")
        end
    end
end

@testset "All common and conditional-gradient methods at a compact interior minimizer" begin
    M = ProxGradCMOPHM
    p = M.PlaneProblem(;pattern="HB",anchors=[zeros(2),zeros(2)],
        centers=[zeros(2),zeros(2)],kappa=[1.,1.],lambda=[0.,0.],
        h=[1.,0.],radius=[0.,1.25],loss=:squared)
    for s in M.plane_settings(p)
        r = M.solve_plane(p,zeros(2);setting=s,track=true,retain_path=true)
        @test (s.id,r.flag,r.metrics[:reason]) == (s.id,:success,"success")
        @test r.x == [0,0] && r.iterations == 0
        @test 0 <= r.metrics[:final_crit_upper] <= 1e-6
        @test r.metrics[:paths] == [r.x]
        c = r.metrics[:counters]
        @test c[:native_models] == 1
        if s.method in (:cg_armijo,:cg_nonmonotone,:lipschitz)
            @test c[:assessment_models] == 1
        else
            @test c[:assessment_models] == 0
        end
        if s.method == :lipschitz
            @test c[:f_evals] == c[:liu_f_evals] == 2
            @test c[:liu_g_evals] == 2
            @test c[:rejected_trials] == 0
        end
    end
    @test_throws ArgumentError M.solve_plane(p,[20.,20.])
end

@testset "Bento normalization, harmonic steps, evaluation cadence and caps" begin
    M = ProxGradCMOPHM
    @test M._plane_bento_direction([3. 0.;0. 4.]) ≈ [-3/8,-1/2]
    @test iszero(M._plane_bento_direction([1. -1.;2. -2.]))
    p = M.PlaneProblem(;pattern="DC",anchors=[[1.,.5],[.2,.8]],
        centers=[[.4,-.1],[-.1,.3]],kappa=[1.,2.],lambda=[.1,.25],loss=:cauchy)
    tick = Ref(0.)
    function nonstationary(p,x,b;quadratic,ledger,kwargs...)
        @test b == 1 && quadratic
        tick[] += 2.
        ledger.counts[:model_calls] += 1
        ledger.counts[:gradients] += 2
        ledger.counts[:support_evals] += 4
        (;status=:certified,lower=big"-0.26",upper=big"-0.25")
    end
    callbacks = Int[]
    r = M.solve_plane(p,zeros(2);setting="bento_subgradient",model=nonstationary,
        track=true,retain_path=true,maxiter=11,clock=()->tick[],
        callback=(k,c,limit)->push!(callbacks,k))
    @test r.flag == :fail_maxit && r.iterations == 11
    c = r.metrics[:counters]
    @test c[:assessment_models] == 2 && c[:native_models] == 0
    @test c[:assessment_grad_evals] == 4 && c[:assessment_support_evals] == 8
    @test r.metrics[:time_assess] == r.metrics[:inclusive_seconds] == 4.
    @test r.metrics[:primary_seconds] == 0.
    @test c[:accepted_trials] == 11 && c[:rejected_trials] == 0
    @test !isnothing(r.metrics[:final_crit_reason]) && isnothing(r.metrics[:final_crit_upper])
    @test callbacks == collect(0:10)
    @test [rec.values[:alpha] for rec in r.history] ≈ [1/k for k in 1:11]
    path = r.metrics[:paths]
    @test length(path) == 12 && path[end] == r.x
    for k in 1:11
        G = M.plane_subgradients(p,path[k])
        v = -vec(sum(G;dims=2))/(2maximum(norm,eachcol(G)))
        @test path[k+1] ≈ M.hyperbolic_exp(path[k],v,1//k) rtol=1e-13 atol=1e-14
    end
    cap = M.solve_plane(p,zeros(2);setting="bento_subgradient",model=nonstationary,maxcalls=1)
    @test cap.flag == :fail_maxsolves && cap.iterations == 0
    @test cap.metrics[:counters][:assessment_models] == 1
    late = M.solve_plane(p,zeros(2);setting="bento_subgradient",model=nonstationary,
        time_limit=1.,clock=()->tick[])
    @test late.flag == :fail_time && late.iterations == 0
    @test late.metrics[:time_assess] == 2.
    stationary = M.PlaneProblem(;pattern="DC",anchors=[zeros(2),zeros(2)],
        centers=[zeros(2),zeros(2)],kappa=[1.,1.],lambda=[.1,.1],loss=:squared)
    zero_run = M.solve_plane(stationary,zeros(2);setting="bento_subgradient")
    @test zero_run.converged && zero_run.iterations == 0
    @test zero_run.metrics[:final_crit_upper] <= 1e-6
    # A rounded cancellation cannot silently create exact zero evidence when
    # the independent common certificate disagrees.
    clash = M.solve_plane(stationary,zeros(2);setting="bento_subgradient",model=nonstationary)
    @test !clash.converged && clash.iterations == 0
    @test clash.metrics[:final_crit_lower] == big".25"
end

@testset "Hyperbolic spectral update uses the accepted transported pair" begin
    M = ProxGradCMOPHM
    p = M.PlaneProblem(;pattern="HB",anchors=[zeros(2),zeros(2)],
        centers=[zeros(2),zeros(2)],kappa=[1.,2.],lambda=[0.,0.],
        h=[1.,0.],radius=[0.,1.25],loss=:squared)
    x0 = BigFloat[.3,.4]
    weight = [1//3,2//3]
    function downhill(p,x,b;ledger,kwargs...)
        ledger.counts[:model_calls] += 1
        g = M.plane_gradients(p,x)
        d = BigFloat[-.08,.01]
        slopes = g'*d
        value = maximum(slopes) + dot(d,d)/(2b)
        z = zero(value)
        (;status=:certified,lower=value,upper=value,value_lower=value,omega=weight,
            direction=d,gradients=g,delta_bounds=[(v,v) for v in slopes],
            g_deltas=fill((z,z),2),base_g_bounds=fill((z,z),2),
            endpoint_g_bounds=fill((z,z),2),precision=256)
    end
    r = M.solve_plane(p,x0;setting=:explicit_n0_spectral,model=downhill,maxiter=1,
        retain_path=true,track=true)
    @test r.flag == :fail_maxit && r.iterations == 1
    @test all(x->M.plane_feasible(p,x),r.metrics[:paths])
    w = BigFloat.(weight)
    at0 = M.hyperbolic_frame(x0)*(M.plane_gradients(p,x0)*w)
    at1 = M.hyperbolic_frame(r.x)*(M.plane_gradients(p,r.x)*w)
    s = -M.hyperbolic_log(r.x,x0)
    y = at1-M.hyperbolic_transport(x0,r.x,at0)
    @test r.history[1].values[:beta_next] ≈ Float64(M._lorentz_dot(s,s)/M._lorentz_dot(s,y))
    @test r.metrics[:counters][:parallel_transport_calls] == 1
end

@testset "Hyperbolic accepted steps retain fixed directions and rejected model work" begin
    M = ProxGradCMOPHM
    p = M.PlaneProblem(;pattern="DC",anchors=[zeros(2),zeros(2)],kappa=[4.,4.])
    # On this geodesic the exact model direction is -4*beta*r, where r
    # is the signed distance from the origin. The unit and half steps fail.
    function axial_model(p,x,b;ledger,kwargs...)
        ledger.counts[:model_calls] += 1
        ledger.counts[:gradients] += 2
        ledger.counts[:support_evals] += 4
        r = asinh(x[1])
        d = -4r*b
        slope = 4r*d
        value = slope+d^2/(2b)
        z = zero(d)
        (;status=:certified,direction=[d,z],omega=[1//2,1//2],
            gradients=[4r 4r;z z],lower=value,upper=value,value_lower=value,
            delta_bounds=fill((slope,slope),2),g_deltas=fill((z,z),2),
            endpoint_g_bounds=fill((z,z),2),base_g_bounds=fill((z,z),2),precision=256)
    end
    for (setting,expected_native,expected_g_rejections) in
            ((:explicit_n1_fixed,2,0),(:objective_n3_fixed,2,2),(:parameter_fixed,4,0))
        r = M.solve_plane(p,[sinh(1.),0.];setting,model=axial_model,retain_path=true,track=true)
        @test r.flag == :success && r.iterations == 1
        @test norm(r.x) < 1e-15
        c = r.metrics[:counters]
        @test c[:native_models] == expected_native
        @test c[:f_evals_rejected] == 4
        @test c[:g_evals_rejected] == expected_g_rejections
        @test c[:rejected_model_grad_evals] == (setting==:parameter_fixed ? 4 : 0)
        @test length(r.metrics[:paths]) == 2
    end
    cap = M.solve_plane(p,[sinh(1.),0.];model=axial_model,max_reductions=1)
    @test cap.flag == :fail_linesearch && cap.iterations == 0
    @test cap.metrics[:counters][:f_evals_rejected] == 4
end

@testset "Damped hyperbolic N1 replay keeps the entire geodesic step" begin
    M = ProxGradCMOPHM
    p = M.plane_instance("DC",:squared,1)
    x = BigFloat[0,0]
    d = BigFloat[.3,-.2]
    full = M.plane_step(x,d,1)
    accepted = M.plane_endpoint(M.plane_step(x,d,.5))
    second = M.plane_step(accepted,BigFloat[-.15,.25],1)
    last = M.plane_endpoint(second)
    h = M._EuclideanReferenceHistory(x)
    M._euclidean_remember_step!(h,:N1,accepted,.5,full)
    M._euclidean_remember_step!(h,:N1,last,1.,second)
    ledger = M.EuclideanLedger()
    ref = M._euclidean_replay_reference(p,h,(control=:N1,),2,512,ledger)
    at(q) = M.plane_bounds(p,q;bits=512)
    mids(v) = Float64.([(l+u)/2 for (l,u) in v])
    f(q) = mids(at(q).smooth)
    g(q) = mids(at(q).support)
    nu = .85*(f(x)-f(accepted)-.5*(g(full)-g(x)))
    @test M._euclidean_midpoints(ref.nu) ≈ .85*(nu+f(accepted)-f(last)-(g(second)-g(accepted)))
    @test h.n1_steps[1][2] === full
    @test h.n1_steps[2][2] === second
    @test ledger.counts[:outer_support_evals] == 10
end

@testset "Damped hyperbolic support and Liu retain feasible near-face points" begin
    M = ProxGradCMOPHM
    # Start just inside H. Its nearly tangential trial has a 256-bit spatial
    # rounding in addition to the exact exponential. Choose an offset where
    # that rounding lies inside too; both points need 512 bits to certify.
    fixture = setprecision(BigFloat,768) do
        step = big(2.)^-130
        for h in .125:.125:2.
            x = [sinh(big(h))-big(2.)^-350,big"0.0"]
            d = [big"0.0",step]
            anchor = [Float64(x[1]),Float64(step/2)]
            p = M.PlaneProblem(;pattern="DH",anchors=[anchor,anchor],h=[0.,h])
            half = M.plane_step(x,d,.5)
            full = M.plane_step(x,d,1.)
            if !M.plane_feasible(p,x;bits=256) && !M.plane_feasible(p,half;bits=256) &&
                    all(y->M.plane_feasible(p,y;bits=512),(x,half,full))
                return (;p,x,d)
            end
        end
        error("could not construct a representably feasible near-face trial")
    end
    p,x,d = fixture.p,fixture.x,fixture.d
    function model_at(bits)
        function nearface_model(p,y,b;ledger,kwargs...)
            ledger.counts[:model_calls] += 1
            v = y==x ? d : zero(d)
            slope = -dot(v,v)
            z = zero(slope)
            (;status=:certified,direction=v,lower=slope/2,upper=slope/2,value_lower=slope/2,
                delta_bounds=fill((slope,slope),2),g_deltas=fill((z,z),2),
                base_g_bounds=fill((z,z),2),endpoint_g_bounds=fill((z,z),2),
                precision=bits)
        end
    end
    for (native_bits,support_calls) in ((512,2),(256,4))
        r = M.solve_plane(p,x;model=model_at(native_bits),track=true,
            tolerance=2.0^-500,max_precision=512)
        @test (r.flag,r.metrics[:reason]) == (:success,"success")
        @test r.iterations == 1
        @test first(r.history).values[:alpha] == .5
        @test r.metrics[:counters][:g_evals_accepted] == support_calls
        @test r.metrics[:counters][:g_evals_rejected] == 0
    end
    function stationary(p,x,b;ledger,kwargs...)
        ledger.counts[:model_calls] += 1
        (;status=:certified,lower=big"0.",upper=big"0.",direction=zeros(BigFloat,2))
    end
    liu = M.solve_plane(p,x;setting=:lipschitz,model=stationary,max_precision=512)
    @test liu.flag == :success
    @test liu.metrics[:counters][:liu_g_evals] == liu.metrics[:counters][:liu_f_evals] == 4
    # A historical reference may contain exactly the same near-face start.
    # Limit and successful retry must both retain the number of attempted
    # scalar evaluations, with no partially reconstructed cache on failure.
    hist = M._EuclideanReferenceHistory(x)
    ledger = M.EuclideanLedger()
    @test_throws M.ModelBudgetError M._euclidean_replay_reference(p,hist,(control=:N0,),
        0,256,ledger;max_precision=256)
    @test isempty(hist.cached) && ledger.counts[:outer_support_evals] == 2
    ref = M._euclidean_replay_reference(p,hist,(control=:N0,),0,256,ledger;max_precision=512)
    @test all(isfinite,M._euclidean_midpoints(ref.F))
    @test ledger.counts[:outer_support_evals] == 6
end

@testset "Both geometric selections reach the outer diagnostic path" begin
    M = ProxGradCMOPHM
    p = M.plane_two_minimizer()
    @test length(M.plane_settings(p)) == 4
    @test_throws ArgumentError M.solve_plane(p,[0.,.001];selection=:positive)
    # Each branch's first accepted update suffices to check the selected
    # oracle, original-coordinate trajectory and post-update cap behavior.
    function first_direction(p,x,b;kwargs...)
        all(iszero,x) || throw(M.ModelBudgetError(:fail_maxsolves,"test stops after the first update"))
        M.plane_model(p,x,b;kwargs...)
    end
    paths = Dict()
    for side in (:negative,:positive)
        r = M.solve_plane(p,zeros(2);selection=side,maxiter=1,retain_path=true,
            model=first_direction)
        @test r.iterations == 1
        @test r.flag == :fail_maxsolves
        path = r.metrics[:paths]
        @test length(path) == 2 && path == [BigFloat[0,0],r.x]
        @test M.plane_feasible(p,r.x)
        paths[side] = path[end]
    end
    @test paths[:negative][2] < 0 < paths[:positive][2]
    @test paths[:negative][1] ≈ paths[:positive][1] rtol=1e-5
end
end
