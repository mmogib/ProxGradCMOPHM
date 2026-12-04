@testset "Independent support LP certificates" begin
    P=ProxGradCMOPHM
    P.interval_scope(128) do C,T
        @test !P.IA.isempty_interval(C(-.0770898)^2)
        @test !P.IA.isempty_interval(C(.295975)^2+C(.104024)^2)
        lo=parse(BigInt,"-104929175682122174393764574653420549695")//
            parse(BigInt,"1361129467683753853853498429727072845824")
        hi=parse(BigInt,"-1639518370033158974902571478959696089")//
            parse(BigInt,"21267647932558653966460912964485513216")
        lo,hi=minmax(lo,hi)
        narrow=P.IA.interval(T,lo,hi)
        squared=P._cert_square(narrow)
        @test P._lower(squared)>=0
        @test P._exact_rational(P._lower(squared))<=hi^2<=lo^2<=P._exact_rational(P._upper(squared))
    end
    for bits in (53,128,256,512,1024),sign in (-1,1)
        exact=sign*(big(2)^200+1)//(big(2)^201+3)
        P.interval_scope(bits) do C,T
            bound=C(exact)
            @test P._exact_rational(P._lower(bound))<=exact<=P._exact_rational(P._upper(bound))
        end
    end
    poly=SupportPolytope([1.0 1.0],[1.0,1.0],[.5])
    @test_throws DimensionMismatch solve_support(poly,[1.0])
    @test_throws DimensionMismatch solve_support(poly,zeros(3))
    @test_throws ArgumentError solve_support(poly,[NaN,0.0])
    vertices=[[1//1,-1//1],[1//1,-1//2],[-1//2,1//1],
              [-1//1,1//1],[-1//1,1//2],[1//2,-1//1]]
    for z in ([1.0,1.0],[1.0,-1.0],[2.0,1.0],[-.3,.7],zeros(2))
        exact=maximum(sum(P._exact_rational(z[j])*v[j] for j in 1:2) for v in vertices)
        result=P.solve_support(poly,z;gap_abs=1e-10)
        @test result.status==:certified
        @test P._exact_rational(result.lower)<=exact<=P._exact_rational(result.upper)
        @test P._gap(result.lower,result.upper)<=1e-10
        @test P.support_feasible(poly,result.primal;bits=result.precision)
    end
    # A deliberately false nominal radius must not weaken the actual-box correction.
    misleading=SupportPolytope(zeros(0,2),ones(2),Float64[];radius=.001)
    cert=P.certify_support(misleading,[1.0,-1.0],zeros(2),zeros(4);bits=128)
    @test cert.lower<=2<=cert.upper
    repaired=P.certify_support(poly,[1.0,1.0],[2.0,2.0],fill(-1.0,6);bits=128)
    @test repaired.lower<=.5<=repaired.upper
    @test P.support_feasible(poly,repaired.primal;bits=128)
    @test all(>=(0),repaired.multipliers)
    tight=P.certify_support(poly,[2.0,1.0],[1.0,-.5],[1.0,0,0,0,1.0,0];bits=128)
    @test tight.lower<=1.5<=tight.upper
    @test P._gap(tight.lower,tight.upper)<=1e-12
end

@testset "Support cache binds all defining constraints" begin
    P=ProxGradCMOPHM; ledger=P.EvalLedger()
    poly=SupportPolytope(zeros(0,2),ones(2),Float64[])
    first=solve_support(poly,[1.0,0.0];ledger)
    poly.box[1]=2.0
    changed=solve_support(poly,[1.0,0.0];ledger)
    @test first.lower<=1<=first.upper
    @test changed.lower<=2<=changed.upper
    @test changed.lower>1
    @test ledger.counts[:g_evals]==2
    # A failed/released cached native state must be rebuilt before any C call.
    P._close_support!(ledger.support_states[poly.H])
    retry=solve_support(poly,[0.0,1.0];ledger)
    @test retry.lower<=1<=retry.upper
    @test ledger.support_states[poly.H].pointer!=C_NULL
    P._close_support!(ledger)
end

@testset "Endpoint support refinement and cumulative budgets" begin
    P=ProxGradCMOPHM
    poly=SupportPolytope([3.0 1.0],ones(2),[.4])
    ledger=P.EvalLedger(;support_gap=1e-10)
    data=(polytopes=[poly],)
    initial=P._support_values(data,[1.0,0.0],53;ledger,phase=:model_endpoint)
    refined=P._support_values(data,[1.0,0.0],256;ledger,phase=:model_endpoint)
    @test P._gap(P._bounds(first(refined))...)<=ldexp(1e-10,-(256-53)÷4)
    @test ledger.counts[:g_evals]==1
    @test ledger.counts[:g_cache_hits]>0
    @test ledger.counts[:g_lp_refinements]>0
    @test length(unique(event[:point_hash] for event in ledger.support_events))==1
    P._close_support!(ledger)
    expired=P.EvalLedger(;inner_deadline_ns=time_ns()-UInt64(1))
    @test_throws P.ModelBudgetError solve_support(poly,[1.0,0.0];ledger=expired)
    @test expired.counts[:g_lp_solves]==0
    model=P.RobustModel(zeros(1,3),zeros(2,3),ones(2),1.0,fill(poly,3))
    @test_throws ArgumentError certify_direction(model,ProductDirection(zeros(1),zeros(2)),
        fill(1/3,3);witness=fill(zeros(2),3))
    capped=P.EvalLedger(;call_limit=0)
    @test_throws P.ModelBudgetError solve_model(model;ledger=capped)
    @test capped.counts[:g_lp_solves]==0
end

@testset "Robust controls, phases and support cache" begin
    P=ProxGradCMOPHM
    poly=SupportPolytope([1.0 1.0],fill(.1,2),[.05])
    problem=P2Problem(:robust,2,2,2,[zeros(2,3),zeros(2,3)],fill(1/3,3,2),[2.0,3.0],
        fill(big(0)//big(1),2,2),zeros(2,2),nothing,0.0,1.0,:squared,1.0,
        Dict{String,Any}("fixture"=>true),[poly,deepcopy(poly)])
    x=ProductPoint(zeros(2),[1.0,-.5])
    for control in (:N0,:N1,:N2,:N3)
        phases=Symbol[]
        r=solve_p2(problem,x;config=P2Config(control=control,maxiter=2,time_limit=120.0,
            inner_time_limit=60.0),track=true,penalty_hook=(phase,z)->push!(phases,phase))
        @test r.flag in (:success,:fail_maxit)
        @test r.iterations>0
        @test :trial ∉ phases
        @test r.metrics[:g_evals_at_rejected_trials]==0
        @test r.metrics[:g_lp_solves]>0
        @test r.metrics[:g_cache_hits]>0
        @test all(h.values[:control_valid] for h in r.history if get(h.values,:accepted,false))
    end
end

@testset "Compact robust model and independent reference" begin
    P=ProxGradCMOPHM
    polys=[SupportPolytope([1.0 1.0],ones(2),[.5]),
           SupportPolytope([1.0 -1.0],fill(.75,2),[.6])]
    model=P.RobustModel([1.0 -.4; .2 .7], [.3 -.5; -.2 .6], [.8,-.4], 1.0, polys)
    result=solve_model(model;gap_abs=1e-8,time_limit=60.0)
    reference=P.robust_reference_candidate(model;time_limit=30.0)
    @test result.status==:certified
    @test result.backend in (:clarabel_compact_float64,:clarabel_compact_bigfloat)
    @test result.gap<=1e-8
    @test abs(result.upper-reference.value)<=1e-6
    @test length(result.deltas)==2
    @test all(P.support_feasible(polys[i],result.witness[i];bits=result.precision) for i in 1:2)
    @test sum(result.omega)==1
    old=deepcopy(result.direction)
    refine_certificate!(result,min(1024,max(128,2result.precision)))
    @test result.direction.xi==old.xi && result.direction.w==old.w
    @test result.gap<=1e-8
    # Deliberately inactive second objective still has an independently solved endpoint LP.
    inactive=P.RobustModel([0.0 0.0],[1.0 100.0; 0.0 0.0],[1.0,0.0],1.0,polys)
    ledger=P.EvalLedger()
    r=solve_model(inactive;ledger,gap_abs=1e-8,time_limit=60.0)
    @test r.status==:certified
    @test length(r.deltas)==2
    @test ledger.counts[:g_evals]>=4
    @test ledger.counts[:g_evals_at_rejected_trials]==0
    R=P._exact_rational; a=R(.75); slab=R(.6)
    vertices1=[[1//1,-1//1],[1//1,-1//2],[-1//2,1//1],
        [-1//1,1//1],[-1//1,1//2],[1//2,-1//1]]
    vertices2=[[a,a],[a,a-slab],[a-slab,a],[-a,-a],[-a,-a+slab],[-a+slab,-a]]
    base=R.(inactive.z); endpoint=base+R.(r.direction.w)
    for (i,vertices) in enumerate((vertices1,vertices2))
        exact=maximum(sum(u.*endpoint) for u in vertices)-maximum(sum(u.*base) for u in vertices)
        @test R(r.deltas[i][1])<=exact<=R(r.deltas[i][2])
    end
    P._close_support!(ledger)
end

@testset "Exact robust model optimum and three-term gap" begin
    P=ProxGradCMOPHM; R=P._exact_rational
    poly=SupportPolytope(zeros(0,2),[.1,.2],Float64[])
    data=P.RobustModel(zeros(1,2),[1.0 1.0; 0.0 0.0],[1.0,0.0],1.0,[poly,deepcopy(poly)])
    r=solve_model(data;gap_abs=1e-10,time_limit=60.0)
    optimum=-R(.1)-1//2
    @test r.status==:certified
    @test R(r.lower)<=optimum<=R(r.upper)
    @test abs(r.direction.w[1]+1)<1e-7
    # A separate exact rational vertex oracle verifies every term of the identity.
    G=R.([.7 -.4]); h=R.([.3 -.5; -.2 .6]); z=R.([.8,-.4])
    omega=[big(1)//big(3),big(2)//big(3)]; xi=R.([-.1]); w=R.([-.2,.3])
    u=[R.([.1,-.2]),R.([-.1,.2])]
    vertices=[R.([a,b]) for a in (-.1,.1),b in (-.2,.2)]
    support(t)=maximum(sum(v[j]*t[j] for j in 1:2) for v in vertices)
    g0=fill(support(z),2); ge=fill(support(z+w),2)
    terms=[sum(G[j,i]*xi[j] for j in 1:1)+sum(h[j,i]*w[j] for j in 1:2)+ge[i]-g0[i] for i in 1:2]
    bH=[sum(omega[i]*G[j,i] for i in 1:2) for j in 1:1]
    bz=[sum(omega[i]*(h[j,i]+u[i][j]) for i in 1:2) for j in 1:2]
    dual=sum(z[j]*sum(omega[i]*u[i][j] for i in 1:2) for j in 1:2)-
        sum(omega.*g0)-(sum(abs2,bH)+sum(abs2,bz))/2
    Q=maximum(terms)+(sum(abs2,xi)+sum(abs2,w))/2
    epigraph=maximum(terms)-sum(omega.*terms)
    support_slack=sum(omega[i]*(ge[i]-sum(u[i][j]*(z[j]+w[j]) for j in 1:2)) for i in 1:2)
    stationarity=(sum(abs2,xi+bH)+sum(abs2,w+bz))/2
    @test all(>=(0),(epigraph,support_slack,stationarity))
    @test Q-dual==epigraph+support_slack+stationarity
    original=P.RobustModel(Float64.(G),Float64.(h),Float64.(z),1.0,[poly,deepcopy(poly)])
    L,ql,U,dd=certify_direction(original,ProductDirection(Float64.(xi),Float64.(w)),omega;
        witness=u,bits=128)
    @test R(L)<=dual
    @test R(ql)<=Q<=R(U)
    critical=P.RobustModel(zeros(2,1),zeros(2,1),zeros(2),1.0,[poly])
    zero_certificate=solve_model(critical;gap_abs=1e-12,time_limit=60.0)
    @test zero_certificate.status==:certified
    @test -zero_certificate.lower<=1e-12
    @test zero_certificate.upper<=0
end

@testset "Bounded robust generated-data model" begin
    problem=generate_instance(block=:robust,d=2,q=20,m=3,h=1,base_id=0)
    point=first(generate_starts(problem;count=5))
    ledger=ProxGradCMOPHM.EvalLedger()
    try
        certificate=solve_model(problem,point;ledger,gap_abs=1e-7,time_limit=120.0)
        @test certificate.status==:certified
        @test certificate.gap<=1e-7
        @test length(certificate.deltas)==3
        @test all(isfinite,certificate.direction.w)
        @test ledger.counts[:g_evals_at_rejected_trials]==0
    finally
        ProxGradCMOPHM._close_support!(ledger)
    end
end
