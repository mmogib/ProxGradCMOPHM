"""Shared wall-clock and work counters for one Euclidean run."""
mutable struct EuclideanLedger
    clock::Function
    started::Float64
    time_limit::Float64
    inner_time_limit::Float64
    maxcalls::Int
    counts::Dict{Symbol,Int}
    times::Dict{Symbol,Float64}
    cached_problem::Union{Nothing,EuclideanProblem}
    cached_x::Any
    base::Dict{Int,NamedTuple}
end
function EuclideanLedger(;time_limit=120.,inner_time_limit=30.,maxcalls=10000,clock=time)
    time_limit>0 && inner_time_limit>0 && maxcalls>=0 || throw(ArgumentError("invalid oracle caps"))
    counts=Dict(key=>0 for key in (:model_calls,:model_solves,:model_refinements,
        :inner_iters,:certificate_calls,:fallback_calls,:gradients,:support_evals))
    times=Dict(:model_seconds=>0.,:certificate_seconds=>0.)
    EuclideanLedger(clock,clock(),time_limit,inner_time_limit,maxcalls,counts,times,
        nothing,nothing,Dict{Int,NamedTuple}())
end
function euclidean_checkpoint!(ledger::EuclideanLedger)
    ledger.clock()-ledger.started<ledger.time_limit ||
        throw(ModelBudgetError(:fail_time,"Euclidean run time limit"))
    nothing
end
function _eu_remaining(req)
    l=req.ledger
    euclidean_checkpoint!(l)
    rem=min(req.deadline,l.started+l.time_limit)-l.clock()
    rem>0 || throw(ModelBudgetError(:fail_inner_time,"cumulative Euclidean model time limit"))
    rem
end
_eu_elapsed(req)=req.spent[]+(req.ledger.clock()-req.started)
function _eu_call!(ledger,key)
    euclidean_checkpoint!(ledger)
    ledger.counts[:model_calls]<ledger.maxcalls || throw(ModelBudgetError(:fail_maxsolves,"model invocation cap"))
    ledger.counts[:model_calls]+=1
    ledger.counts[key]+=1
end

mutable struct EuclideanCertificate
    request::NamedTuple
    evidence::NamedTuple
end
Base.getproperty(c::EuclideanCertificate,k::Symbol)=k in (:request,:evidence) ?
    getfield(c,k) : getproperty(getfield(c,:evidence),k)
Base.propertynames(c::EuclideanCertificate,private::Bool=false)=
    (:request,:evidence,propertynames(getfield(c,:evidence))...)

function _eu_base(req,bits,C)
    p,x,l=req.p,req.x,req.ledger
    if l.cached_problem!==p || l.cached_x!=x
        l.cached_problem=p
        l.cached_x=copy(x)
        empty!(l.base)
    end
    get!(l.base,bits) do
        xx=C.(x)
        active=findall(i->any(>(0),p.weights[i,:]),axes(p.weights,1))
        l.counts[:gradients]+=length(active)
        raw_grad=Dict(i=>_eu_grad(p.name,xx,i,C) for i in active)
        l.counts[:support_evals]+=length(active)
        raw_g=Dict(i=>_eu_support_enclosure(p,x,i,C) for i in active)
        grad=hcat([_eu_mix(p,k,i->raw_grad[i],C) for k in axes(p.weights,2)]...)
        g=[_eu_mix(p,k,i->raw_g[i],C) for k in axes(p.weights,2)]
        (;grad,g,active)
    end
end

# Dualizing each support LP gives B'(y^+-y^-)=x+d with nonnegative
# multipliers. Write y^+-y^-=q0+v and y^++y^-=|q0|+w. Thus B'v=d
# (up to the explicit base residual), and ±(q0+v)<=|q0|+w. Centering
# prevents the common large constant support at x from dominating the QP.
function _eu_candidate(req,base,::Type{T},goal) where {T}
    p,x,l=req.p,req.x,req.ledger
    xx=T.(x)
    G=T.(IA.mid.(base.grad))
    n,m=size(G)
    active=base.active
    nb=length(active)
    t=n+1
    nv=t+2n*nb
    ne=nb*n
    nr=ne+2n*nb+2n+m
    row=Int[]; col=Int[]; val=T[]
    rhs=zeros(T,nr)
    function add(i,j,a)
        if !iszero(a)
            push!(row,i); push!(col,j); push!(val,a)
        end
    end
    scale=T(2)^ceil(Int,log2(max(one(T),maximum(abs,G),T(p.delta))))
    support_constant=zeros(T,m)
    for (h,i) in enumerate(active)
        _eu_remaining(req)
        B=T.(p.B[i])
        q0=transpose(p.inverse[i])*xx
        # Same fixed preconditioner also gives higher precision candidates.
        for _ in 1:cld(precision(T),42)
            q0+=transpose(p.inverse[i])*(xx-transpose(B)*q0)
        end
        residual=xx-transpose(B)*q0
        for j=1:n
            eq=(h-1)*n+j
            v=t+2n*(h-1)+j
            w=v+n
            add(eq,j,-1)
            for k=1:n
                add(eq,t+2n*(h-1)+k,B[k,j])
            end
            rhs[eq]=residual[j]
            r=ne+2n*(h-1)+j
            add(r,v,1); add(r,w,-1); rhs[r]=abs(q0[j])-q0[j]
            add(r+n,v,-1); add(r+n,w,-1); rhs[r+n]=abs(q0[j])+q0[j]
            for k=1:m
                add(nr-m+k,w,T(p.weights[i,k])*T(p.delta)/scale)
            end
        end
        support_constant+=T.(p.weights[i,:]).*(T(p.delta)*sum(abs,q0))
    end
    for j=1:n
        r=ne+2n*nb+j
        add(r,j,1); rhs[r]=T(p.upper[j])-xx[j]
        add(r+n,j,-1); rhs[r+n]=xx[j]-T(p.lower[j])
    end
    for k=1:m
        r=nr-m+k
        for j=1:n
            add(r,j,G[j,k]/scale)
        end
        add(r,t,-1)
        rhs[r]=(T(IA.mid(base.g[k]))-support_constant[k])/scale
    end
    A=sparse(row,col,val,nr,nv)
    diag=zeros(T,nv)
    req.quadratic && (diag[1:n].=inv(T(req.beta)*scale))
    P=spdiagm(0=>diag)
    c=zeros(T,nv); c[t]=one(T)
    tol=max(10eps(T),min(T==Float64 ? T(1e-12) : T(1e-18),T(goal)/(100scale)))
    settings=Clarabel.Settings{T}(verbose=false,max_iter=300,max_threads=1,time_limit=_eu_remaining(req),
        tol_gap_abs=tol,tol_gap_rel=tol,tol_feas=tol,
        reduced_tol_gap_abs=tol,reduced_tol_gap_rel=tol,reduced_tol_feas=tol)
    if T==BigFloat
        tiny=max(eps(T)^2,tol^2)
        settings.static_regularization_constant=tiny
        settings.static_regularization_proportional=eps(T)^2
        settings.dynamic_regularization_eps=tiny
        settings.dynamic_regularization_delta=tol/100
        settings.iterative_refinement_reltol=tol/100
        settings.iterative_refinement_abstol=tol/100
    end
    solver=Clarabel.Solver{T}()
    Clarabel.setup!(solver,P,c,A,rhs,[Clarabel.ZeroConeT(ne),Clarabel.NonnegativeConeT(nr-ne)],settings)
    solver.settings.time_limit=_eu_remaining(req)
    sol=Clarabel.solve!(solver)
    l.counts[:inner_iters]+=Int(sol.iterations)
    _eu_remaining(req)
    all(isfinite,sol.x) && all(isfinite,sol.z) || error("nonfinite Clarabel candidate ($(sol.status))")
    omega=_simplex(sol.z[end-m+1:end])
    z=Dict{Int,Vector{T}}()
    for (h,i) in enumerate(active)
        mass=sum(omega[k]*_exact_rational(p.weights[i,k]) for k=1:m)
        z[i]=iszero(mass) ? zeros(T,n) : -scale.*sol.z[(h-1)*n+1:h*n]./T(mass)
    end
    (;d=sol.x[1:n],omega,z)
end

# For each repaired vector z, the original constraint ||B_i z||∞<=delta
# follows directly from a directed upper bound before multiplication by s.
# The represented witness is the exact product s*raw, not a rounded vector.
function _eu_witness(p,i,raw,C)
    z=BigFloat.(raw)
    product,error=_eu_product(p.B[i],z,C)
    bound=IA.sup(C(maximum(abs,product))+error)
    scale=bound<=p.delta ? BigFloat(1) : IA.inf(C(p.delta)/C(bound))
    (;raw=z,scale),C.(z).*C(scale)
end

function _eu_certify(req,base,candidate,C,bits;fixed_direction=false)
    p,x=req.p,req.x
    beta=C(req.beta)
    n,m=size(base.grad)
    omega=candidate.omega
    # Project the endpoint as an exact dyadic sum. This also makes the
    # returned displacement an exact difference from the original point.
    xr=_exact_rational.(x)
    ur=clamp.(xr+_exact_rational.(candidate.d),_exact_rational.(p.lower),_exact_rational.(p.upper))
    u=_dyadic_float.(ur)
    d=_dyadic_float.(ur-xr)
    di=C.(d)
    c=[sum(C(omega[k])*base.grad[j,k] for k=1:m) for j=1:n]
    offset=-sum(C(omega[k])*base.g[k] for k=1:m)
    witnesses=Dict{Int,NamedTuple}()
    for i in base.active
        witness,z=_eu_witness(p,i,candidate.z[i],C)
        witnesses[i]=witness
        mass=sum(C(omega[k])*C(p.weights[i,k]) for k=1:m)
        c+=mass.*z
        offset+=mass*sum(z[j]*C(x[j]) for j=1:n)
    end
    lower=offset
    for j=1:n
        lo=C(p.lower[j])-C(x[j])
        hi=C(p.upper[j])-C(x[j])
        if req.quadratic
            minimizer=_interval_min((hi,_interval_max((lo,-beta*c[j]))))
            lower+=c[j]*minimizer+minimizer^2/(C(2)*beta)
        else
            lower+=_interval_min((c[j]*lo,c[j]*hi))
        end
    end
    zero_step=all(iszero,d)
    ge=if zero_step
        base.g
    else
        req.ledger.counts[:support_evals]+=length(base.active)
        raw=Dict(i=>_eu_support_enclosure(p,u,i,C) for i in base.active)
        [_eu_mix(p,k,i->raw[i],C) for k=1:m]
    end
    gd=zero_step ? fill(C(0),m) : ge-base.g
    slopes=[sum(base.grad[j,k]*di[j] for j=1:n) for k=1:m]
    deltas=slopes+gd
    value=_interval_max(deltas)+(req.quadratic ? sum(v^2 for v in di)/(C(2)*beta) : C(0))
    if !fixed_direction && IA.sup(value)>0
        d=fill(BigFloat(0),n); ge=base.g; gd=fill(C(0),m); slopes=fill(C(0),m)
        deltas=fill(C(0),m); value=C(0)
    end
    lb=first(_bounds(lower))
    vl,ub=_bounds(value)
    lb<=ub || throw(ModelBudgetError(:numerical_error,"inconsistent Euclidean certificate"))
    delta_bounds=_bounds.(deltas)
    (;status=:certified,direction=d,lower=lb,upper=ub,value_lower=vl,deltas=last.(delta_bounds),
        delta_bounds,smooth_slopes=_bounds.(slopes),g_deltas=_bounds.(gd),base_g_bounds=_bounds.(base.g),
        endpoint_g_bounds=_bounds.(ge),endpoint_support=IA.mid.(ge),gradients=IA.mid.(base.grad),
        omega,beta=req.beta,precision=bits,elapsed=_eu_elapsed(req),
        dual_omega=omega,dual_witness=witnesses,dual_precision=bits)
end

function _eu_solve(req,previous,gap_rel)
    l=req.ledger
    best=previous
    detail=""
    for (index,bits) in enumerate((min(128,req.max_precision),128,256,512,1024))
        bits>req.max_precision && break
        _eu_remaining(req)
        if index>1
            _eu_call!(l,:fallback_calls)
        end
        goal=if isnothing(best) || gap_rel==0 || best.upper>=0
            req.gap_abs
        else
            min(req.gap_abs,gap_rel*(-best.upper))
        end
        try
            evidence=interval_scope(bits) do C,T
                base=_eu_base(req,bits,C)
                candidate=_eu_candidate(req,base,index==1 ? Float64 : BigFloat,goal)
                started=l.clock()
                l.counts[:certificate_calls]+=1
                try
                    _eu_certify(req,base,candidate,C,bits)
                finally
                    l.times[:certificate_seconds]+=l.clock()-started
                end
            end
            _eu_remaining(req)
            if !isnothing(best)
                dual=evidence.lower>best.lower ? evidence : best
                evidence=evidence.upper<best.upper ? evidence : best
                evidence=merge(evidence,(lower=dual.lower,dual_omega=dual.dual_omega,dual_witness=dual.dual_witness,
                    dual_precision=dual.dual_precision,elapsed=_eu_elapsed(req)))
            end
            best=evidence
            gap=_gap(best.lower,best.upper)
            if gap<=req.gap_abs && _relative_gap_ok(gap,best.upper,gap_rel)
                return best
            end
            detail="certified gap $(Float64(gap))"
        catch err
            (err isa InterruptException || err isa ModelBudgetError) && rethrow()
            detail=sprint(showerror,err)
        end
    end
    _eu_remaining(req)
    throw(ModelBudgetError(:fail_inner_certificate,"Euclidean model gap unresolved: $detail"))
end

function euclidean_model(p,x,beta;quadratic=true,ledger=EuclideanLedger(),gap_abs=1e-7,
        gap_rel=0.,max_precision=1024)
    beta>0 && isfinite(beta) && gap_abs>0 && gap_rel>=0 && max_precision in (53,128,256,512,1024) ||
        throw(ArgumentError("invalid model parameters"))
    all(isfinite,x) && all(p.lower .<= x .<= p.upper) || throw(ArgumentError("base outside box"))
    _eu_call!(ledger,:model_solves)
    started=ledger.clock()
    req=(;p,x=copy(x),beta,quadratic,ledger,gap_abs,max_precision,started,spent=Ref(0.),
        deadline=started+ledger.inner_time_limit)
    try
        EuclideanCertificate(req,_eu_solve(req,nothing,gap_rel))
    finally
        elapsed=ledger.clock()-started
        req.spent[]+=elapsed
        ledger.times[:model_seconds]+=elapsed
    end
end

function _eu_balance(c)
    previous=c.request
    l=previous.ledger
    euclidean_checkpoint!(l)
    remaining=l.inner_time_limit-previous.spent[]
    remaining>0 || throw(ModelBudgetError(:fail_inner_time,"cumulative Euclidean model time limit"))
    remaining
end
function _eu_continue(f,c)
    remaining=_eu_balance(c)
    l=c.request.ledger
    _eu_call!(l,:model_refinements)
    started=l.clock()
    req=merge(c.request,(;started,deadline=started+remaining))
    try
        result=f(req)
        _eu_remaining(req)
        result
    finally
        elapsed=l.clock()-started
        req.spent[]+=elapsed
        l.times[:model_seconds]+=elapsed
    end
end

function euclidean_refine!(c::EuclideanCertificate;gap_rel=.01)
    _eu_balance(c)
    gap=_gap(c.lower,c.upper)
    gap<=c.request.gap_abs && _relative_gap_ok(gap,c.upper,gap_rel) && return c
    _eu_continue(c) do req
        c.evidence=_eu_solve(req,c.evidence,gap_rel)
        c.request=req
        c
    end
end

"""Narrow the enclosures for a fixed line-search direction. No new QP/LP is
solved. Every copy debits the same native model's remaining time balance."""
function euclidean_direction_bounds(c::EuclideanCertificate;bits=256)
    bits<=c.precision && return c
    bits in (128,256,512,1024) && bits<=c.request.max_precision ||
        throw(ArgumentError("unsupported Euclidean continuation precision"))
    _eu_continue(c) do req
        evidence=interval_scope(bits) do C,T
            base=_eu_base(req,bits,C)
            candidate=(d=c.direction,omega=c.dual_omega,
                z=Dict(i=>w.raw.*w.scale for (i,w) in c.dual_witness))
            start=req.ledger.clock()
            req.ledger.counts[:certificate_calls]+=1
            try
                _eu_certify(req,base,candidate,C,bits;fixed_direction=true)
            finally
                req.ledger.times[:certificate_seconds]+=req.ledger.clock()-start
            end
        end
        evidence.direction==c.direction || error("fixed Euclidean direction changed")
        dual=c.lower>evidence.lower ? c.evidence : evidence
        updated=merge(evidence,(lower=dual.lower,dual_omega=dual.dual_omega,dual_witness=dual.dual_witness,
            dual_precision=dual.dual_precision,omega=c.omega,value_lower=max(c.value_lower,evidence.value_lower),
            upper=min(c.upper,evidence.upper)))
        EuclideanCertificate(req,updated)
    end
end
