@testset "SQP-GS" begin
@testset "SQP-GS translation is available" begin
    @test isdefined(ProxGradCMOPHM, :sqpgs_solve)
    @test isdefined(ProxGradCMOPHM, :SQPGSPortableRNG)
end

if isdefined(ProxGradCMOPHM, :sqpgs_solve)
@testset "SQP-GS working precision is independent of its caller" begin
    precisions=Int[]
    function fixture(x)
        push!(precisions,precision(BigFloat))
        (sum(abs2,x)/2,copy(x),Float64[],zeros(0,length(x)))
    end
    setprecision(BigFloat,128) do
        sqpgs_solve(fixture,[.2];pI=Int[],iter_max=2,seconds=120.)
        @test precision(BigFloat)==128
    end
    @test !isempty(precisions) && all(==(256),precisions)
end

@testset "SQP-GS portable random stream" begin
    rng = SQPGSPortableRNG(1)
    @test [sqpgs_uniform!(rng) for _ in 1:5] ==
        [16807, 282475249, 1622650073, 984943658, 1144108930] ./ 2147483647
    @test SQPGSPortableRNG(0).state == 2147483646
    @test SQPGSPortableRNG(2147483647).state == 1
    rng = SQPGSPortableRNG(1)
    u1, u2, ur = 16807/2147483647, 282475249/2147483647, 1622650073/2147483647
    normal = sqrt(-2log(u1)) .* [cos(2pi*u2), sin(2pi*u2)]
    @test sqpgs_ball!(rng,2,0.1) ≈ 0.1sqrt(ur) .* normal ./ norm(normal) atol=2e-17
    odd = SQPGSPortableRNG(1)
    sqpgs_ball!(odd,1,1.0)
    @test odd.state == 1622650073 # discard the unused second normal
    @test odd.draws == 3
    @test sqpgs_ball!(SQPGSPortableRNG(12),3,0.0) == zeros(3)
end

@testset "SQP-GS BFGS history preserves positive curvature" begin
    data=ProxGradCMOPHM.JSON.parsefile(joinpath(@__DIR__,"fixtures","sqpgs_bfgs_cancellation.json"))
    s=Float64.(reduce(vcat,permutedims.(data["s"])))
    y=Float64.(reduce(vcat,permutedims.(data["y"])))
    H=ProxGradCMOPHM._sqpgs_hessian(s,y,data["epsilon"])
    @test isposdef(Symmetric(BigFloat.(H)))
end

@testset "SQP-GS smooth and inequality fixtures" begin
    smooth(x) = (0.5sum(abs2,x), copy(x), Float64[], zeros(0,length(x)))
    trace=Any[]
    result=sqpgs_solve(smooth,[1.0];pI=Int[],observer=e->push!(trace,e))
    result.code==:SUCCESS || @show result.diagnostics result.x result.epsilon
    @test result.code == :SUCCESS
    @test abs(only(result.x)) < 1e-5
    @test result.qp_solves == result.iterations
    qp=filter(e->e.event==:qp,trace)
    @test first(qp).d ≈ [-0.1] atol=1e-8
    @test first(qp).lambdaO ≈ [0.1] atol=1e-9
    @test first(qp).phi_red ≈ 0.005 atol=1e-9
    @test first(filter(e->e.event==:parameters,trace)).null_step
    @test first(filter(e->e.event==:iterate,trace)).x == [1.0]
    # min x^2/2 subject to x>=1; start infeasible.
    constrained(x) = (0.5sum(abs2,x),copy(x),[1-x[1]],reshape([-1.0],1,1))
    result=sqpgs_solve(constrained,[0.0];pI=[2],seed=21)
    @test result.code == :SUCCESS
    @test result.x[1] ≈ 1.0 atol=1e-7
    @test result.violation <= 1e-10
    # A constant violated constraint is infeasible stationary, never success.
    impossible(x) = (0.0,zeros(length(x)),[1.0],zeros(1,length(x)))
    result=sqpgs_solve(impossible,[0.0];pI=[2])
    @test result.code == :INFEASIBLE_STATIONARY
    @test result.violation == 1.0
    @test result.kkt == 1.0
end

@testset "SQP-GS nonsmooth samples and endpoint status" begin
    # Objective |x|, independent component sampling, and exact sample stream.
    nonsmooth(x) = (abs(x[1]),[sign(x[1])],[abs(x[1])-0.3, x[1]-2],
        reshape([sign(x[1]),1.0],2,1))
    trace=Any[]
    result=sqpgs_solve(nonsmooth,[0.2];pO=2,pI=[2,2],iter_max=1,
        observer=e->push!(trace,e),seed=7)
    @test result.code == :MAXITER_REACHED
    @test result.iterations == 1
    q=only(filter(e->e.event==:qp,trace))
    rng=SQPGSPortableRNG(7)
    @test q.samples ≈ hcat([0.2],[[0.2]+sqpgs_ball!(rng,1,0.1) for _ in 1:6]...)
    @test length(q.lambdaO)==3
    @test length.(q.lambdaI)==[3,3]
    @test result.sampled_points == 12 # initialization and accepted/null update
    @test result.uniform_draws == 36
    for _ in 1:6; sqpgs_ball!(rng,1,0.05); end
    @test result.random_state == rng.state
    # A timed-out function evaluation is retained and never leads to success.
    ticks=Ref(0.0)
    timed(x)=begin ticks[]+=2; (sum(abs2,x),2x,Float64[],zeros(0,length(x))) end
    result=sqpgs_solve(timed,[1.0];pI=Int[],seconds=1.0,clock=()->ticks[])
    @test result.code == :MAXTIME_REACHED
    @test result.f_evals==1
    @test result.qp_solves==0
    @test result.x==[1.0]
    @test sqpgs_solve(timed,[1.0];pI=Int[],seconds=0.0,clock=()->ticks[]).f_evals==0
    bad(x) = (NaN,copy(x),Float64[],zeros(0,length(x)))
    @test sqpgs_solve(bad,[1.0];pI=Int[]).code == :QP_ERROR
    @test_throws ArgumentError sqpgs_solve(nonsmooth,[0.2];pE=[1])
    # Work must remain visible even when a model's own budget check throws.
    worktrace=Any[]
    budget_error=ErrorException("fixture callback budget")
    calls=Ref(0)
    throwing(x)=begin
        calls[]+=1
        calls[]>3 && throw(budget_error)
        (0.5sum(abs2,x),copy(x),Float64[],zeros(0,length(x)))
    end
    @test_throws ErrorException sqpgs_solve(throwing,[1.0];pI=Int[],
        observer=e->push!(worktrace,e))
    finished=filter(e->e.event==:finished,worktrace)
    @test length(finished)==1
    if length(finished)==1
        @test only(finished).f_evals==4
        @test only(finished).qp_solves==3
    end
end

@testset "SQP-GS upstream iteration details" begin
    # A large smooth gradient forces real steps; curvature belongs to the
    # displacement before the current step and uses successive QP gradients.
    quadratic(x)=(10sum(abs2,x),20x,Float64[],zeros(0,length(x)))
    trace=Any[]
    result=sqpgs_solve(quadratic,[2.0];pI=Int[],iter_max=3,observer=e->push!(trace,e))
    result.code==:MAXITER_REACHED || @show result.diagnostics result.x result.epsilon
    @test result.code == :MAXITER_REACHED
    qp=filter(e->e.event==:qp,trace)
    it=filter(e->e.event==:iterate,trace)
    @test qp[1].H == ones(1,1)
    @test qp[2].H == ones(1,1)
    @test it[2].s[:,1] ≈ qp[2].x-qp[1].x
    @test it[2].y[:,1] ≈ qp[2].gradient-qp[1].gradient
    @test it[2].s[:,1] != it[2].x-qp[2].x
    @test qp[3].H ≈ it[2].H
    @test qp[3].H[1,1] ≈ 2.0
    # A penalty decrease keeps the previously cached merit during the
    # parameter update; the next full point update refreshes it.
    infeasible(x)=(2.0,zeros(length(x)),[1.0],zeros(1,length(x)))
    trace=Any[]
    sqpgs_solve(infeasible,[0.0];pI=[0],iter_max=1,observer=e->push!(trace,e))
    q=only(filter(e->e.event==:qp,trace))
    p=only(filter(e->e.event==:parameters,trace))
    z=only(filter(e->e.event==:iterate,trace))
    @test p.rho == q.rho/2
    @test p.phi == q.phi == 1.2
    @test z.phi == 1.1
    # The original line search takes its last halved step even if every
    # Armijo trial fails; it stops testing at eps(Float64), not a user cap.
    inconsistent(x)=(-100x[1],[100.0],Float64[],zeros(0,length(x)))
    trace=Any[]
    sqpgs_solve(inconsistent,[0.0];pI=Int[],iter_max=1,observer=e->push!(trace,e))
    trials=filter(e->e.event==:trial,trace)
    @test length(trials)==53
    @test all(!e.accepted for e in trials)
    @test last(trials).alpha == eps(Float64)
    @test only(filter(e->e.event==:iterate,trace)).alpha == eps(Float64)/2
end
@testset "SQP-GS counts function batches without an evaluation cutoff" begin
    # Rejected Armijo trials exercise over 4,000 batches on a tiny affine
    # model. The native iteration limit must remain the stopping condition.
    fixture(x)=(only(x),[1.0],Float64[],zeros(0,1))
    values(x)=(;f=Inf,c=Float64[])
    trace=Any[]
    result=sqpgs_solve(fixture,[0.0];pI=Int[],iter_max=90,seconds=120.,
        value_callback=values,observer=e->e.event==:finished && push!(trace,e))
    @test result.code == :MAXITER_REACHED
    @test result.iterations == 90
    @test result.counters.function_batches > 4000
    @test only(trace).counters.function_batches == result.counters.function_batches
    @test !hasproperty(SQPGS_DEFAULTS,:maxeval)
    @test !hasproperty(ProxGradCMOPHM.SPD_SQPGS_DEFAULTS,:maxeval)
end
@testset "SQP-GS Armijo rejects nonfinite trial values without requesting gradients" begin
    derivatives=Float64[]
    function bounded_gradient(x)
        abs(x[1])<=.4 || throw(DomainError(x,"gradient requested at an unrepresentable trial"))
        push!(derivatives,x[1])
        (100(x[1]-.25)^2,[200(x[1]-.25)],Float64[],zeros(0,1))
    end
    values(x)=abs(x[1])>.4 ? (;f=Inf,c=Float64[]) : (;f=100(x[1]-.25)^2,c=Float64[])
    trace=Any[]
    result=sqpgs_solve(bounded_gradient,[.1];pI=Int[],iter_max=1,
        value_callback=values,observer=e->push!(trace,e))
    @test result.code==:MAXITER_REACHED
    @test .1<only(result.x)<.4
    trials=filter(e->e.event==:trial,trace)
    @test any(e->isinf(e.phi) && !e.accepted,trials)
    @test last(trials).accepted && last(trials).alpha<1.
    @test length(derivatives)==result.g_evals==2
    @test result.f_evals==result.g_evals+length(trials)
    @test result.counters.function_batches==2+length(trials)
end
@testset "SQP-GS QP observation cannot alter the solve" begin
    fixture(x)=(sum(abs2,x)/2,copy(x),[-1.],zeros(1,length(x)))
    baseline=sqpgs_solve(fixture,[.2];pI=[2],iter_max=2,seed=17)
    events=Any[]
    function observe(event)
        push!(events,deepcopy(event))
        if event.event==:problem
            fill!(event.H,NaN);fill!(event.A,NaN);fill!(event.cost,NaN);fill!(event.b,NaN)
        end
    end
    observed=sqpgs_solve(fixture,[.2];pI=[2],iter_max=2,seed=17,qp_observer=observe)
    @test observed.x==baseline.x && observed.code==baseline.code
    @test observed.iterations==baseline.iterations && observed.counters==baseline.counters
    problems=filter(e->e.event==:problem,events);candidates=filter(e->e.event==:candidate,events)
    @test length(problems)==length(candidates)==observed.qp_solves
    @test first(problems).n_primary==1
    @test size(first(problems).A,2)==length(first(candidates).primal)
end
end
end
