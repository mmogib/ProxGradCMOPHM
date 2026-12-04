@testset "SPD local epigraph oracle interface" begin
    @test isdefined(ProxGradCMOPHM, :spd_model)
    @test isdefined(ProxGradCMOPHM, :SPDLocalModel)
end

@testset "Original SPD support requests and internal model component work" begin
    O = ProxGradCMOPHM
    X = Matrix{Float64}(I,3,3)
    p = O.SPDProblem(;Si=[X,X,X])
    x = O.spd_pack(X)
    ledger = O.EuclideanLedger()
    function native(req,seed,seconds)
        @test ledger.counts[:support_evals] == p.m
        outside = O._spd_native_terms(req,x)
        @test outside.hi > O.SPD_BOX_UPPER
        @test ledger.counts[:support_evals] == p.m
        @test get(ledger.counts,:spd_model_component_evals,0) == p.m
        (;direction=copy(seed),code=:XTOL_REACHED)
    end
    c = O.spd_model(p,x,1.;ledger,native_solver=native)
    @test c.threshold_eligible
    @test ledger.counts[:support_evals] == 2*p.m  # Base and independently evaluated endpoint.
    @test get(ledger.counts,:spd_model_component_evals,0) == p.m
end

@testset "Commuting SPD epigraph and actual model value" begin
    O = ProxGradCMOPHM
    for n in (3,5), quadratic in (true,false)
        X = Matrix{Float64}(I,n,n)
        S = Matrix(Diagonal([1.3;ones(n-1)]))
        p = O.SPDProblem(;Si=[S,S],lambda=[.02,.04])
        x = O.spd_pack(X)
        ledger = O.EuclideanLedger(;time_limit=120.,inner_time_limit=60.)
        c = O.spd_model(p,x,1.;quadratic,ledger)
        # At I the distance to I is ||v|| and both smooth gradients are axial.
        # The second component has the larger positive distance coefficient.
        expected = quadratic ? .26 : log(2.)
        @test c isa O.SPDLocalModel
        @test c.status === :local_candidate && c.threshold_eligible
        @test c.direction[1] ≈ expected atol=4e-4
        @test norm(c.direction[2:end]) < 2e-3
        d = Float64.(c.direction)
        actual = -.3d[1]+.04norm(d)+(quadratic ? dot(d,d)/2 : 0.)
        @test c.value ≈ actual atol=5e-13
        @test c.lower == c.upper == c.value_lower == c.value
        @test sum(c.omega) ≈ 1 && all(>=(0),c.omega)
        @test ledger.counts[:spd_native_calls] == 1
        @test ledger.counts[:spd_candidate_checks] == 1
        @test ledger.counts[:support_evals] == 2*p.m
        @test ledger.counts[:spd_model_component_evals] == p.m*ledger.counts[:spd_constraint_evals]
    end
end

@testset "Independent SPD seed comparison, box checks, and restoration" begin
    O = ProxGradCMOPHM
    X = Matrix{Float64}(I,3,3)
    p = O.SPDProblem(;Si=[1.2X,1.2X],lambda=zeros(2))
    x = O.spd_pack(X)
    warm = 4 .* x
    for (mode, expected, wins, ties, rejected) in
            ((:better,.2,1,0,0),(:tie,.05,0,1,0),(:outside,.05,0,0,1))
        ledger = O.EuclideanLedger()
        seeds = Vector{Vector{Float64}}()
        function native(req,seed,seconds)
            push!(seeds,copy(seed))
            value = length(seeds)==1 || mode === :tie ? .05 : mode === :better ? .2 : 1.
            (;direction=value .* x, code=:XTOL_REACHED)
        end
        c = O.spd_model(p,x,1.;ledger,warm_start=()->copy(warm),native_solver=native)
        @test length(seeds)==2 && iszero(norm(first(seeds)))
        @test seeds[2] ≈ .5 .* x
        @test c.direction ≈ expected .* x
        @test ledger.counts[:spd_warm_attempts] == 1
        @test ledger.counts[:spd_warm_halvings] == 3
        @test ledger.counts[:spd_warm_restorations] == 1
        @test ledger.counts[:spd_warm_wins] == wins
        @test ledger.counts[:spd_warm_ties] == ties
        @test ledger.counts[:spd_feasibility_rejections] == rejected
        @test ledger.counts[:spd_native_XTOL_REACHED] == 2
        @test ledger.counts[:model_calls] == 2
        @test ledger.counts[:model_solves] == 1 && ledger.counts[:spd_extra_seed_calls] == 1
    end
end

@testset "Convergence breaks equal-value SPD seed ties" begin
    O = ProxGradCMOPHM
    X = Matrix{Float64}(I,3,3)
    p = O.SPDProblem(;Si=[X,X],lambda=zeros(2))
    x = O.spd_pack(X)
    for (first_code,second_code,expected) in
        ((:MAXEVAL_REACHED,:XTOL_REACHED,:warm),(:MAXTIME_REACHED,:XTOL_REACHED,:warm),
         (:XTOL_REACHED,:MAXEVAL_REACHED,:zero),(:XTOL_REACHED,:FTOL_REACHED,:zero))
        ledger = O.EuclideanLedger()
        native = (req,seed,seconds)->(;direction=zero.(seed),
            code=all(iszero,seed) ? first_code : second_code)
        result = try
            O.spd_model(p,x,1.;ledger,warm_start=.05 .* x,native_solver=native)
        catch err
            err isa O.ModelBudgetError || rethrow()
            err
        end
        @test result isa O.SPDLocalModel
        if result isa O.SPDLocalModel
            @test result.seed == expected
            @test result.native_code == (expected == :zero ? first_code : second_code)
            @test result.threshold_eligible && iszero(result.value)
        end
        @test ledger.counts[:spd_warm_ties] == 1
        @test ledger.counts[:spd_warm_wins] == 0
    end
end

@testset "No local threshold from a cutoff or infeasible native result" begin
    O = ProxGradCMOPHM
    X = Matrix{Float64}(I,3,3)
    p = O.SPDProblem(;Si=[X,X],lambda=zeros(2))
    x = O.spd_pack(X)
    function failed_status(f)
        err = try
            f()
            nothing
        catch e
            e
        end
        @test err isa O.ModelBudgetError
        err isa O.ModelBudgetError ? err.status : nothing
    end
    @test failed_status(()->O.spd_model(p,x,1.;maxeval=1)) === :fail_inner_evaluations
    @test failed_status(()->O.spd_model(p,x,1.;ledger=O.EuclideanLedger(;maxcalls=0))) === :fail_maxsolves
    for (v,code,want) in ((x,:SUCCESS,:fail_inner_local),(zero.(x),:MAXTIME_REACHED,:fail_inner_time))
        native = (req,seed,seconds)->(;direction=v,code)
        @test failed_status(()->O.spd_model(p,x,1.;native_solver=native)) === want
    end
    p_descent=O.SPDProblem(;Si=[1.2X,1.2X],lambda=zeros(2))
    function incomplete(req,seed,seconds)
        iszero(norm(seed)) && return (;direction=zero.(x),code=:XTOL_REACHED)
        (;direction=.2 .* x,code=:MAXEVAL_REACHED)
    end
    @test failed_status(()->O.spd_model(p_descent,x,1.;warm_start=.1 .* x,
        native_solver=incomplete)) === :fail_inner_evaluations
    @test failed_status(()->O.spd_model(p,x,1.;warm_start=zero.(x),
        ledger=O.EuclideanLedger(;maxcalls=1),native_solver=incomplete)) === :fail_maxsolves
    # A transported start and both attempts share one cumulative clock.
    for (elapsed,time_limit,inner_time_limit,want) in
            ((31.,120.,30.,:fail_inner_time),(16.,15.,30.,:fail_time))
        t=Ref(0.)
        ledger=O.EuclideanLedger(;clock=()->t[],time_limit,inner_time_limit)
        shares=Float64[]
        function timed(req,seed,seconds)
            push!(shares,seconds)
            t[]+=length(shares)==1 ? 5. : elapsed-5.
            (;direction=zero.(x),code=:SUCCESS)
        end
        @test failed_status(()->O.spd_model(p,x,1.;ledger,warm_start=zero.(x),
            native_solver=timed)) === want
        @test shares ≈ [min(time_limit,inner_time_limit)/2,min(time_limit,inner_time_limit)-5.]
        @test ledger.times[:model_seconds] == elapsed
    end
end

@testset "SPD local weight fit includes active box normals" begin
    O=ProxGradCMOPHM
    X=Matrix{Float64}(I,3,3)
    x=O.spd_pack(X)
    p=O.SPDProblem(;Si=[Matrix(Diagonal([3.,.5,1.])),Matrix(Diagonal([3.,1.25,1.]))],
        lambda=zeros(2))
    d=O.spd_pack(Matrix(Diagonal([log(2.),0.,0.])))
    native=(req,seed,seconds)->(;direction=d,code=:XTOL_REACHED)
    ledger=O.EuclideanLedger()
    c=O.spd_model(p,x,1.;ledger,native_solver=native)
    @test c.omega ≈ [1/3,2/3] atol=2e-4
    @test c.fit_residual < 1e-4 && c.fit_normal_count >= 1
    @test ledger.counts[:spd_fit_iterations] > 0
    # A repeated top eigenvalue needs an off-diagonal multiplier in its
    # two-dimensional eigenspace to balance this smooth gradient.
    S=[3. .5 0.; .5 3. 0.; 0. 0. 1.]
    repeated=O.SPDProblem(;Si=[S,S],lambda=zeros(2))
    d2=O.spd_pack(Matrix(Diagonal([log(2.),log(2.),0.])))
    native2=(req,seed,seconds)->(;direction=d2,code=:XTOL_REACHED)
    c2=O.spd_model(repeated,x,1.;native_solver=native2)
    @test c2.fit_normal_count == 3
    @test c2.fit_residual < 1e-7
end

@testset "Noncommuting SPD model derivatives and distance cusp" begin
    O=ProxGradCMOPHM
    X=[1.2 .13 -.08; .13 .93 .055; -.08 .055 1.11]
    x=O.spd_pack(X)
    d=[.17,-.12,.08,.055,-.1,.075]
    h=[.1,.32,-.07,.28,.11,-.03]
    root=sqrt(Symmetric(X))
    J=O._spd_endpoint_jacobian((;root),d)
    step=2e-6
    fd=(Float64.(O.spd_step(x,d+step*h,1)) - Float64.(O.spd_step(x,d-step*h,1)))/(2step)
    @test J*h ≈ fd atol=2e-9
    # A nonzero smooth gradient can be balanced by a distance subgradient at I.
    X0=Matrix{Float64}(I,3,3)
    S=Matrix(Diagonal([1.03,1.,1.]))
    p=O.SPDProblem(;Si=[S,S],lambda=[.05,.05])
    native=(req,seed,seconds)->(;direction=zero.(seed),code=:XTOL_REACHED)
    c=O.spd_model(p,O.spd_pack(X0),1.;native_solver=native)
    @test c.fit_residual < 1e-8
    @test sum(c.omega) ≈ 1 && all(>=(0),c.omega)
end
