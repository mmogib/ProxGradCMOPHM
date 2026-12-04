@testset "Hyperbolic-plane certified polar oracle interface" begin
    @test isdefined(ProxGradCMOPHM, :plane_model)
    @test isdefined(ProxGradCMOPHM, :plane_refine!)
    @test isdefined(ProxGradCMOPHM, :plane_direction_bounds)
end

@testset "Nonorigin Cauchy models with mixed finite and indicator terms" begin
    O=ProxGradCMOPHM
    setprecision(BigFloat,256) do
        x=BigFloat[.2,-.15];beta=big".8"
        for pattern in ("CHB","DCH")
            p=O.PlaneProblem(;pattern,loss=:cauchy,
                anchors=[[.7,.1],[-.3,.9],[.4,-.2]],
                centers=[[.2,.1],[-.1,.2],[0.,0.]],lambda=[.1,.2,0.],
                h=fill(.8,3),theta=fill(.4,3),radius=fill(1.25,3))
            function penalties(y)
                [kind=='D' ? BigFloat(p.lambda[i])*O.hyperbolic_distance(y,p.centers[i]) :
                    kind=='C' ? BigFloat(p.lambda[i])*(cosh(O.hyperbolic_distance(y,p.centers[i]))-1) :
                    BigFloat(0) for (i,kind) in enumerate(pattern)]
            end
            G=O.plane_gradients(p,x);g0=penalties(x)
            function value(v)
                y=O.hyperbolic_exp(x,v,1)
                O.plane_feasible(p,y;bits=512) || return BigFloat(Inf)
                maximum(G'*v+penalties(y)-g0)+dot(v,v)/(2beta)
            end
            c=O.plane_model(p,x,beta;ledger=O.EuclideanLedger(;time_limit=180.,inner_time_limit=160.))
            sampled=minimum(value(BigFloat(r)*BigFloat[cos(BigFloat(t)),sin(BigFloat(t))])
                for r in 0:.15:.9 for t in -pi:pi/6:pi)
            @test c.lower<=sampled
            @test c.value_lower<=value(c.direction)<=c.upper
            @test c.upper-c.lower<=big"1e-7"
        end
    end
end

@testset "Certified radial, compact, boundary and distance-cusp models" begin
    O = ProxGradCMOPHM
    x = zeros(2)
    axial = [sinh(1.),0.]
    anchored = O.PlaneProblem(;pattern="DC",anchors=[axial,axial])
    generous() = O.EuclideanLedger(;time_limit=180.,inner_time_limit=160.)
    free = O.plane_model(anchored,x,1.;ledger=generous())
    root = asinh(BigFloat(axial[1]))
    @test free.lower <= -root^2/2 <= free.upper
    @test free.upper-free.lower <= big"1e-7"
    @test norm(free.direction-[root,0]) < 5e-4
    @test sum(free.omega) ≈ 1 && all(>=(0),free.omega)
    compact = O.PlaneProblem(;pattern="DB",anchors=[axial,axial])
    lp = O.plane_model(compact,x,1.;quadratic=false,ledger=generous())
    @test lp.lower <= -root*big"1.25" <= lp.upper
    @test lp.upper-lp.lower <= big"1e-7"
    @test_throws ArgumentError O.plane_model(anchored,x,1.;quadratic=false)
    # x lies exactly on the half-plane boundary. The best ray runs along it.
    boundary = O.PlaneProblem(;pattern="DH",anchors=fill([1.,1.],2))
    c = O.plane_model(boundary,x,1.;ledger=generous())
    gy = asinh(sqrt(big"2"))/sqrt(big"2")
    @test c.lower <= -gy^2/2 <= c.upper
    @test c.direction[1] <= 0 && abs(c.direction[2]-gy)<5e-4
    cusp = O.PlaneProblem(;pattern="DC",anchors=[[0.,0.],[sinh(5.),0.]],
        centers=[axial,[0.,0.]],lambda=[3.,0.],kappa=ones(2))
    cc = O.plane_model(cusp,x,1.;ledger=generous())
    @test cc.lower <= root^2/2-3root <= cc.upper
    @test cc.upper-cc.lower <= big"1e-7"
end

@testset "Original polar model, independent grid and cumulative budgets" begin
    O = ProxGradCMOPHM
    p = O.PlaneProblem(;pattern="DC",anchors=[[1.,.4],[.7,-.3]],
        centers=[[.2,.5],[-.4,.1]],lambda=[.17,.09])
    x = [.3,-.2]
    ledger = O.EuclideanLedger(;time_limit=180.,inner_time_limit=160.)
    c = O.plane_model(p,x,.6;ledger)
    function sample(r,t)
        v = [cos(t),sin(t)]
        xs=BigFloat.(x)
        xt=sqrt(1+dot(xs,xs))
        spatial=cosh(r)*xs+sinh(r)*(v+xs*dot(xs,v)/(1+xt))
        time=cosh(r)*xt+sinh(r)*dot(xs,v)
        vals = map(1:2) do i
            a,b = BigFloat.(p.anchors[i]),BigFloat.(p.centers[i])
            at,bt=sqrt(1+dot(a,a)),sqrt(1+dot(b,b))
            da=acosh(xt*at-dot(xs,a))
            g = -(da/sinh(da))*(a+xs*(dot(xs,a)/(1+xt)-at))
            initial=xt*bt-dot(xs,b)
            h=max(big"1",time*bt-dot(spatial,b))
            delta = i==1 ? acosh(h)-acosh(initial) : h-initial
            r*dot(v,g)+p.lambda[i]*delta
        end
        maximum(vals)+r^2/(2BigFloat(.6))
    end
    @test c.lower <= minimum(sample(big(r),big(t)) for r in 0:.1:1.5 for t in -π:.1:π)
    actual=sample(norm(c.direction),atan(c.direction[2],c.direction[1]))
    @test c.value_lower <= actual <= c.upper
    @test c.upper-c.lower <= big"1e-7"
    f = O.plane_direction_bounds(c;bits=256)
    @test f.direction == c.direction && f.omega == c.omega
    @test f.request.spent === c.request.spent && ledger.counts[:model_refinements]==1
    f.request.spent[]=ledger.inner_time_limit
    @test_throws O.ModelBudgetError O.plane_refine!(f;gap_rel=.01)
    @test_throws O.ModelBudgetError O.plane_model(p,x,1.;ledger=O.EuclideanLedger(;maxcalls=0))
    ticking() = let t=Ref(0.)
        ()->(t[]+=.1)
    end
    for (total,inner,flag) in ((.15,30.,:fail_time),(120.,.15,:fail_inner_time))
        limited=O.EuclideanLedger(;clock=ticking(),time_limit=total,inner_time_limit=inner)
        failure=try
            O.plane_model(p,x,1.;ledger=limited)
            nothing
        catch err
            err
        end
        @test failure isa O.ModelBudgetError
        @test failure.status == flag
    end
end

@testset "Long radial distance and derivative remain enclosed" begin
    O=ProxGradCMOPHM
    O.interval_scope(128) do C,T
        # Center is exp_o(e1), direction is the ray through it. At r=1000
        # its distance is exactly 999 and its derivative is exactly one.
        q=(;kind='D',g=[C(0),C(0)],d=C(1),b=[-sinh(C(1)),C(0)],
            a=cosh(C(1)),lam=C(1),ball=C(0))
        z=O._polar_terms((;quadratic=false,ledger=O.EuclideanLedger()),q,C(1000),C(1),C(0),C)
        @test O._lower(z.value) <= 998 <= O._upper(z.value)
        @test O._lower(z.dr) <= 1 <= O._upper(z.dr)
    end
end

@testset "Analytically specified reflected global directions" begin
    O=ProxGradCMOPHM
    p=O.plane_two_minimizer()
    getbranch(s)=O.plane_model(p,zeros(2),1.;selection=s,
        ledger=O.EuclideanLedger(;time_limit=180.,inner_time_limit=160.))
    n,q=getbranch(:negative),getbranch(:positive)
    @test n.direction[2]<0<q.direction[2]
    @test n.direction == [q.direction[1],-q.direction[2]]
    r=norm(n.direction)
    @test r>1 && abs(coth(r)/r-inv(sinh(r)^2)-inv(3tanh(big"1")))<big"1e-7"
    @test n.lower<=r^2/2-3n.direction[1]<=n.upper
    @test n.upper-n.lower<=big"1e-7" && n.lower==q.lower
    @test n.request.ledger.counts[:radial_solves]==1
    @test n.request.ledger.counts[:radial_iterations]>0
end

@testset "Polar work counts retain rejected endpoint attempts" begin
    O=ProxGradCMOPHM
    p=O.PlaneProblem(;pattern="DB",anchors=fill([1.,0.],2))
    ledger=O.EuclideanLedger(;time_limit=180.,inner_time_limit=160.)
    c=O.plane_model(p,zeros(2),1.;quadratic=false,ledger)
    counts=ledger.counts
    @test counts[:radial_solves]>0 && counts[:radial_iterations]>0
    @test counts[:angular_cells]>0 && counts[:incumbent_evaluations]>0
    @test counts[:model_component_evals]>=2*counts[:radial_iterations]
    O.interval_scope(c.precision) do C,T
        rows=O._polar_base(c.request,C,c.precision).rows
        approx=O._polar_float.(rows)
        before=copy(counts)
        O._polar_numeric(c.request,approx[1],.5,1.,0.)
        O._polar_terms(c.request,rows[1],C(.5),C(1),C(0),C)
        @test counts[:model_component_evals]==before[:model_component_evals]+2
        @test counts[:support_evals]==before[:support_evals]
        # Three trials are outside the ball. The fourth trial is feasible.
        state=Ref{Any}((e=c.evidence,fit=(;omega=c.omega,mu=zeros(2))))
        candidates=O._PolarCandidate[]
        O._polar_propose!(state,candidates,c.request,rows,approx,1.,0.,1.25*(1+1e-10),
            C,c.precision)
        @test !isempty(candidates)
        @test counts[:incumbent_evaluations]==before[:incumbent_evaluations]+4
        @test counts[:feasibility_refinements]==before[:feasibility_refinements]+3
        @test counts[:support_evals]==before[:support_evals]+8
        baseline=copy(counts)
        verified=O._polar_selected(c.request,candidates,c.lower,0.,rows,approx,C,c.precision)
        @test counts[:incumbent_evaluations]==baseline[:incumbent_evaluations]+1
        @test counts[:multiplier_fits]==baseline[:multiplier_fits]+1
        @test verified.upper-verified.lower<=c.request.gap_abs
    end
end

@testset "Compact angle candidates discard superseded evidence" begin
    O=ProxGradCMOPHM
    candidates=O._PolarCandidate[]
    req=(gap_abs=.1,)
    evidence(d,u)=(direction=BigFloat.(d),upper=BigFloat(u),endpoint_g_bounds=[(0.,0.)])
    O._polar_remember!(candidates,req,evidence([0,-1],-.95),big"-1.0")
    O._polar_remember!(candidates,req,evidence([1,0],-.97),big"-1.0")
    @test length(candidates)==2
    # A later angle with a weaker upper certificate cannot win the selection.
    O._polar_remember!(candidates,req,evidence([0,1],-.96),big"-1.0")
    @test length(candidates)==2
    @test fieldnames(eltype(candidates))==(:angle,:direction,:upper)
    @test first(candidates).direction isa NTuple{2,BigFloat}
    O._polar_remember!(candidates,req,evidence([1,1],-1.2),BigFloat(-1.2))
    @test only(candidates).direction==(BigFloat(1),BigFloat(1))
end

@testset "Smallest wrapped angle among certified epsilon candidates" begin
    O=ProxGradCMOPHM
    # Both components are a linear axial slope plus the quadratic. The
    # axial minimizer is unique. Of the initially evaluated 30-degree rays,
    # -pi/6, 0 and pi/6 all meet a 0.12 absolute gap. -pi/3 does not.
    # Selecting the smallest eligible angle must therefore move off axis.
    p=O.PlaneProblem(;pattern="DC",anchors=fill([1.,0.],2))
    c=O.plane_model(p,zeros(2),1.;gap_abs=.12,
        ledger=O.EuclideanLedger(;time_limit=180.,inner_time_limit=160.))
    t=atan(c.direction[2],c.direction[1])
    @test t ≈ -π/6 atol=1e-12
    @test c.selection==:epsilon_smallest_angle
    @test c.upper-c.lower<=.12
    q=sum(abs2,c.direction)/2-asinh(big"1")*c.direction[1]
    @test c.value_lower<=q<=c.upper
    @test O._polar_angle(BigFloat[-1,0]) == -BigFloat(π)
    # Tight relative certification at a nonunit beta excludes the two side
    # candidates that met the first pass's absolute gap.
    c2=O.plane_model(p,zeros(2),2.;gap_abs=.24,
        ledger=O.EuclideanLedger(;time_limit=180.,inner_time_limit=160.))
    @test c2.selected_angle ≈ -π/6 atol=1e-12
    O.plane_refine!(c2;gap_rel=.01)
    @test abs(c2.selected_angle)<big"1e-12"
    @test c2.upper-c2.lower <= .01*(-c2.upper)
end
