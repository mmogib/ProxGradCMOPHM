@testset "Euclidean stored data and analytic front checks" begin
    for (name,n,m) in ((:JOS1,100,2),(:FDS,5,3),(:SD,4,2))
        p=euclidean_instance(name)
        @test length(p.lower)==n && length(p.B)==m
        @test all(b->size(b)==(n,n),p.B)
        @test 0.02<=p.delta_hat<=0.10
        @test p.delta_original==p.delta_hat*norm(p.xhat)
        @test p.delta==(name==:JOS1 ? min(p.delta_original,0.1*p.tau) : p.delta_original)
        @test euclidean_data(euclidean_from_data(euclidean_data(p)))==euclidean_data(p)
        starts=euclidean_starts(p;count=2)
        @test starts==euclidean_starts(p;count=2)
        @test all(x->all(p.lower .<= x .<= p.upper),starts)
        check=euclidean_front_check(p)
        @info "Data-only test of distinct objective minimizers" name check
        @test check.passed
        s=euclidean_scalarization(p,fill(1/m,m))
        @test only(euclidean_values(s,p.xhat))≈sum(euclidean_values(p,p.xhat))/m
        @test size(euclidean_gradients(s,p.xhat))==(n,1)
        @test euclidean_lipschitz(p)>0
        if name==:JOS1
            @test euclidean_smooth(p,zeros(n))==[0.,4.]
            @test euclidean_gradients(p,zeros(n))[:,2]==fill(-4/n,n)
            @test 2//n<=euclidean_lipschitz(p)<2/n+1e-12
        elseif name==:FDS
            @test euclidean_smooth(p,zeros(n))≈[sum(j^5 for j=1:n)/n^2,1.,(n+2)/6]
            G=euclidean_gradients(p,zeros(n))
            @test G[:,1]≈[-4j^4/n^2 for j=1:n]
            @test G[:,3]≈[-j*(n-j+1)/(n*(n+1)) for j=1:n]
            @test 588//5<=euclidean_lipschitz(p)<117.600000001
        else
            @test euclidean_smooth(p,ones(n))≈[3+2sqrt(2),4+4sqrt(2)]
            @test euclidean_gradients(p,ones(n))[:,2] ≈ -[2,2sqrt(2),2sqrt(2),2]
            @test euclidean_lipschitz(p)==4
        end
    end
end

@testset "Dense original JOS1 support and proximal certificate" begin
    p=euclidean_instance(:JOS1)
    n=length(p.lower)
    euclidean_model(euclidean_warmup_problem(),[.5,.25],1.;
        ledger=EuclideanLedger(;time_limit=180.,inner_time_limit=180.))
    # These are model calls only. At the origin the first objective supplies
    # the exact optimal value zero, also checking a degenerate support face.
    for x in (p.xhat,zeros(n))
        ledger=EuclideanLedger()
        c=euclidean_model(p,x,1.;ledger)
        @test c.status==:certified && 0<=c.upper-c.lower<=big"1e-7"
        @test c.elapsed<=ledger.inner_time_limit
        @test all(p.lower .<= x+c.direction .<= p.upper)
        if iszero(x)
            @test c.lower<=0<=c.upper
        else
            @test c.upper<0
        end
        setprecision(BigFloat,256) do
            xx=BigFloat.(x)
            u=xx+c.direction
            slopes=BigFloat[]
            for i in eachindex(p.B)
                # Independent verification of the candidate model value by
                # solving the original two dense linear systems, without D.
                A=lu(transpose(BigFloat.(p.B[i])))
                g0=BigFloat(p.delta)*sum(abs,A\xx)
                g1=BigFloat(p.delta)*sum(abs,A\u)
                gradient=2 .* (xx .- 2(i-1)) ./ n
                push!(slopes,dot(gradient,c.direction)+g1-g0)
                witness=c.dual_witness[i]
                z=Rational{BigInt}.(witness.raw).*Rational{BigInt}(witness.scale)
                @test norm(Rational{BigInt}.(p.B[i])*z,Inf)<=Rational{BigInt}(p.delta)
            end
            value=maximum(slopes)+sum(abs2,c.direction)/2
            @test c.value_lower-big"1e-60"<=value<=c.upper+big"1e-60"
        end
    end
end

@testset "Original-box Euclidean model certificates" begin
    p=euclidean_instance(:FDS)
    data=euclidean_data(p)
    n=length(p.lower)
    data["B"]=[[[Float64(i==j) for j=1:n] for i=1:n] for _=1:3]
    p=euclidean_from_data(data)
    p=euclidean_scalarization(p,[0.0,1.0,0.0])
    x=fill(0.5,n)
    gradient=euclidean_gradients(p,x)[:,1]
    for quadratic in (true,false)
        ledger=EuclideanLedger(;inner_time_limit=120.,time_limit=180.)
        c=euclidean_model(p,x,1.;quadratic,ledger)
        # The identity supports reduce to delta*||u||_1.  Independent
        # one-dimensional enumerations give the exact separable optimum.
        expected=sum(eachindex(x)) do j
            v=gradient[j]
            candidates=[p.lower[j],0.,p.upper[j]]
            if quadratic
                push!(candidates,clamp(x[j]-v-p.delta,0.,p.upper[j]))
                push!(candidates,clamp(x[j]-v+p.delta,p.lower[j],0.))
            end
            minimum(v*(u-x[j])+p.delta*(abs(u)-abs(x[j]))+
                (quadratic ? (u-x[j])^2/2 : 0.) for u in candidates)
        end
        @test c.status==:certified
        @test c.lower <= expected+1e-12 && expected-1e-12 <= c.upper
        @test c.upper-c.lower<=big"1e-7"
        @test c.value_lower<=c.upper<=0
        @test all(p.lower .<= x+c.direction .<= p.upper)
        @test c.delta_bounds[1][2]==c.deltas[1]
        @test c.g_deltas[1][1] <= c.g_deltas[1][2]
        @test sum(c.omega)==1
        @test ledger.counts[:model_calls]==1
        @test ledger.counts[:inner_iters]>0
        before=ledger.counts[:inner_iters]
        tight=ProxGradCMOPHM.euclidean_direction_bounds(c;bits=256)
        @test tight.direction==c.direction && tight.upper<=c.upper && tight.lower>=c.lower
        @test ledger.counts[:inner_iters]==before && ledger.counts[:model_calls]==2
        @test tight.request.spent===c.request.spent
    end
    now=Ref(0.)
    l=EuclideanLedger(;clock=()->now[],time_limit=300.,inner_time_limit=60.,maxcalls=1)
    c=euclidean_model(p,x,1.;ledger=l)
    now[]=61.
    # Another model's assessment time belongs to the run, not to this
    # model's cumulative budget. A completed certificate costs no new call.
    @test euclidean_refine!(c;gap_rel=.01)===c
    @test_throws ProxGradCMOPHM.ModelBudgetError euclidean_model(p,x,1.;ledger=l)
    now[]=301.
    @test_throws ProxGradCMOPHM.ModelBudgetError euclidean_refine!(c;gap_rel=.01)
    bad=euclidean_data(p)
    bad["lower"][1]=Inf
    @test_throws ArgumentError euclidean_from_data(bad)
    @test_throws ArgumentError euclidean_scalarization(p,[-.5,1.,.5])
    @test_throws ArgumentError euclidean_starts(p;count=-1)
end

@testset "Dense short Euclidean LP and QP" begin
    for name in (:FDS,:SD)
        p=euclidean_instance(name)
        for quadratic in (false,true)
            c=euclidean_model(p,p.xhat,1//5;quadratic)
            @test c.upper<=0 && c.upper-c.lower<=big"1e-7"
            @test sum(c.dual_omega)==1
            @test length(c.smooth_slopes)==length(p.B)
        end
    end
end
