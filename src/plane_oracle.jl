"""Certified original hyperbolic model, with one cumulative native time balance."""
mutable struct PlaneCertificate
    request::NamedTuple
    evidence::NamedTuple
end
Base.getproperty(c::PlaneCertificate,k::Symbol)=k in (:request,:evidence) ?
    getfield(c,k) : getproperty(getfield(c,:evidence),k)
Base.propertynames(c::PlaneCertificate,private::Bool=false)=
    (:request,:evidence,propertynames(getfield(c,:evidence))...)

const _PLANE_WORK_COUNTERS=(:radial_solves,:radial_iterations,:angular_cells,
    :model_component_evals,:incumbent_evaluations,:feasibility_refinements)
function _polar_count!(req,key)
    counts=req.ledger.counts
    counts[key]=get(counts,key,0)+1
end

# Along a ray each ambient linear form is A*cosh(r)+(B·u)*sinh(r).
# The center form is -<center,y>_L; the half-plane uses <normal,y>_L.
function _polar_base(req,C,bits)
    p,x,l=req.p,req.x,req.ledger
    if !isequal(l.cached_x,(p,x))
        l.cached_x=(p,copy(x))
        empty!(l.base)
    end
    get!(l.base,bits) do
        xx=C.(x)
        y,F=hyperbolic_point(xx),hyperbolic_frame(xx)
        l.counts[:gradients]+=length(p.pattern)
        l.counts[:support_evals]+=length(p.pattern)
        rows=map(eachindex(p.anchors)) do i
            kind=p.pattern[i]
            g=_plane_grad(p,xx,i,C)
            eta=g+_plane_subgrad(p,xx,i,C)
            if kind=='H'
                n=_plane_normal(p,i,C)
                cov=[n[1],n[2],-n[3]]
                a=_dot(y,cov); b=[_dot(view(F,:,j),cov) for j in axes(F,2)]
                d=C(0)
            else
                center=C.(p.centers[i])
                d=_plane_dist(xx,center)
                a=cosh(d); b=-_plane_toward(xx,center)
            end
            lam=C(p.lambda[i])
            gb=kind=='C' ? lam*(a-C(1)) : kind=='D' ? lam*d : C(0)
            (;kind,g,eta,a,b,d,lam,gb,ball=C(p.radius[i]))
        end
        (;rows)
    end
end

# An individual supporting subgradient at the base underestimates its
# geodesically convex component along every exponential ray. At a minimizer
# the model is <=0, giving the coercive radius below. A ball also bounds CG.
function _polar_radius(req,rows,C)
    balls=[IA.sup(q.d+q.ball) for q in rows if q.kind=='B']
    radius=req.quadratic ? minimum(IA.sup(C(2)*C(req.beta)*sqrt(sum(abs2,q.eta))) for q in rows) :
        minimum(balls)
    isempty(balls) || (radius=min(radius,minimum(balls)))
    # cosh(d(y,b)) >= cosh(r-d(x,b)). A component <=0 at a
    # minimizer bounds the exponential even for very large beta.
    for q in rows
        if q.kind=='C' && IA.inf(q.lam)>0
            rhs=q.a+sqrt(sum(abs2,q.g))*C(radius)/q.lam
            radius=min(radius,IA.sup(q.d+acosh(rhs)))
        end
    end
    radius
end

function _polar_evidence(req,rows,d,C,bits)
    _polar_count!(req,:incumbent_evaluations)
    l=req.ledger
    tic=l.clock()
    l.counts[:certificate_calls]+=1
    try
        baseg=[q.gb for q in rows]
        zero_step=all(iszero,d)
        if zero_step
            eg=baseg
        else
            trial=plane_step(req.x,d,1)
            l.counts[:support_evals]+=length(rows)
            pairs=try
                plane_bounds(req.p,trial;bits,smooth=false,support=true).support
            catch err
                err isa DomainError || rethrow()
                return nothing
            end
            all(pair->all(isfinite,pair),pairs) || return nothing
            eg=[IA.interval(typeof(IA.inf(C(0))),lo,hi) for (lo,hi) in pairs]
        end
        slopes=[_dot(q.g,C.(d)) for q in rows]
        gd=zero_step ? [C(0) for q in rows] : eg-baseg
        delta=slopes+gd
        value=_interval_max(delta)+(req.quadratic ? sum(abs2,C.(d))/(C(2)*C(req.beta)) : C(0))
        vl,ub=_bounds(value)
        db=_bounds.(delta)
        (;status=:certified,direction=d,upper=ub,value_lower=vl,deltas=last.(db),
            delta_bounds=db,smooth_slopes=_bounds.(slopes),g_deltas=_bounds.(gd),
            base_g_bounds=_bounds.(baseg),endpoint_g_bounds=_bounds.(eg),
            endpoint_support=IA.mid.(eg),gradients=hcat([IA.mid.(q.g) for q in rows]...),
            beta=req.beta,precision=bits)
    finally
        l.times[:certificate_seconds]+=l.clock()-tic
    end
end
_polar_iv(a,b)=IA.interval(typeof(a),a,b)
function _polar_floor(v,lo)
    _polar_iv(max(IA.inf(v),lo),max(IA.sup(v),lo))
end
function _polar_clip(v,lo,hi)
    _polar_iv(clamp(IA.inf(v),lo,hi),clamp(IA.sup(v),lo,hi))
end

# Values and partial derivatives on an entire polar rectangle. D uses its
# global metric Lipschitz bounds at a cusp. At large radii log(cosh(distance))
# is computed after factoring out exp(r); no large nearly equal coshes are
# subtracted. A±B have the exact positive lower bound exp(-d(x,center)).
function _polar_terms(req,q,r,ct,st,C)
    _polar_count!(req,:model_component_evals)
    z=C(0); o=C(1)
    v=q.g[1]*ct+q.g[2]*st
    vt=-q.g[1]*st+q.g[2]*ct
    b=q.b[1]*ct+q.b[2]*st
    bt=-q.b[1]*st+q.b[2]*ct
    value=v*r
    dr,dt=v,vt*r
    h,hr,ht=z,z,z
    if q.kind=='H'
        if _iszero(q.a)
            h,ht=b,bt  # divide by tanh(r)>0; r=0 is separately retained
        else
            t=tanh(r)
            h=q.a+b*t
            hr=b*(o-t^2); ht=bt*t
        end
    elseif q.kind=='B' || !_iszero(q.lam)
        triangle=sinh(q.d)
        if q.kind=='D' && IA.sup(r)>240
            floor=IA.inf(exp(-q.d))
            plus=_polar_floor(q.a+b,floor)
            minus=_polar_floor(q.a-b,floor)
            tiny=exp(-C(2)*r)
            den=plus+minus*tiny
            logcosh=_polar_floor(r+log(den/C(2)),IA.inf(z))
            s=sqrt(_nonnegative(-expm1(-C(2)*logcosh)))
            dist=logcosh+log1p(s)
            if IA.inf(s)>0
                gr=_polar_clip((plus-minus*tiny)/(den*s),-IA.inf(o),IA.sup(o))
                gt=bt*(o-tiny)/(den*s)
            else
                gr=_polar_iv(-IA.inf(o),IA.sup(o))
                gt=_polar_iv(-typeof(IA.inf(r))(Inf),typeof(IA.inf(r))(Inf))
            end
            value+=q.lam*(dist-q.d); dr+=q.lam*gr; dt+=q.lam*gt
        else
            # cosh(r-d)+(sinh(d)+B)*sinh(r) is a sum of nonnegative
            # quantities even on the center ray. Its derivative is stable too.
            corr=_polar_floor(triangle+b,IA.inf(z))
            ch=cosh(r-q.d)+corr*sinh(r)
            ch=_polar_floor(ch,IA.inf(o))
            chr=sinh(r-q.d)+corr*cosh(r); cht=bt*sinh(r)
            if q.kind=='B'
                h=ch-cosh(q.ball); hr=chr; ht=cht
            elseif q.kind=='C'
                value+=q.lam*(ch-q.a); dr+=q.lam*chr; dt+=q.lam*cht
            else
                dist=acosh(ch)
                ss=sqrt(_nonnegative((ch-o)*(ch+o)))
                oneval=IA.inf(o); lip=IA.sup(sinh(r))
                if IA.inf(ss)>0
                    gr=_polar_clip(chr/ss,-oneval,oneval)
                    gt=_polar_clip(cht/ss,-lip,lip)
                else
                    gr=_polar_iv(-oneval,oneval); gt=_polar_iv(-lip,lip)
                end
                value+=q.lam*(dist-q.d); dr+=q.lam*gr; dt+=q.lam*gt
            end
        end
    end
    if req.quadratic
        value+=r^2/(C(2)*C(req.beta))
        dr+=r/C(req.beta)
    end
    (;value,dr,dt,h,hr,ht)
end

# The floating-point ray solver only proposes candidates. The radial objective
# is convex on its feasible segment. Bisect a monotone active subgradient,
# including the radial endpoints; explicit center rays also try the cusp.
function _polar_float(q)
    f=x->Float64(IA.mid(x))
    (;kind=q.kind,g=f.(q.g),b=f.(q.b),a=f(q.a),d=f(q.d),
        lam=f(q.lam),ball=f(q.ball))
end
function _polar_numeric(req,q,r,ct,st)
    _polar_count!(req,:model_component_evals)
    b=q.b[1]*ct+q.b[2]*st; bt=-q.b[1]*st+q.b[2]*ct
    v=q.g[1]*ct+q.g[2]*st; vt=-q.g[1]*st+q.g[2]*ct
    value=r*v; dr=v; dt=r*vt
    h,hr,ht=-Inf,0.,0.
    if q.kind=='H'
        th=tanh(r)
        h=q.a+b*th; hr=b*(1-th^2); ht=bt*th
    elseif q.kind=='B' || !iszero(q.lam)
        if r>320 && q.kind=='D'
            plus=max(exp(-q.d),q.a+b)
            dist=r+log(plus)
            value+=q.lam*(dist-q.d); dr+=q.lam; dt+=q.lam*bt/plus
        elseif r>700
            return (;value=Inf,dr=Inf,dt=0.,h,hr,ht)
        else
            corr=max(0.,sinh(q.d)+b)
            ch=max(1.,cosh(r-q.d)+corr*sinh(r))
            chr=sinh(r-q.d)+corr*cosh(r); cht=bt*sinh(r)
            if q.kind=='B'
                h=ch-cosh(q.ball); hr=chr; ht=cht
            elseif q.kind=='C'
                value+=q.lam*(ch-q.a); dr+=q.lam*chr; dt+=q.lam*cht
            else
                value+=q.lam*(acosh(ch)-q.d)
                ss=sqrt((ch-1)*(ch+1))
                if ss>0
                    dr+=q.lam*clamp(chr/ss,-1.,1.)
                    dt+=q.lam*cht/ss
                end
            end
        end
    end
    if req.quadratic
        value+=r^2/(2Float64(req.beta)); dr+=r/Float64(req.beta)
    end
    (;value,dr,dt,h,hr,ht)
end
function _polar_ray(req,rows,radius,ct,st)
    _polar_count!(req,:radial_solves)
    l=req.ledger
    l.counts[:inner_iters]+=1
    _eu_remaining(req)
    lim=radius
    for q in rows
        b=q.b[1]*ct+q.b[2]*st
        if q.kind=='H' && b>0 && b*tanh(lim)>-q.a
            lim=min(lim,atanh(clamp(-q.a/b,0.,prevfloat(1.))))
        elseif q.kind=='B'
            plus=max(exp(-q.d),q.a+b)
            cb=cosh(q.ball)
            disc=max(0.,cb^2-plus*(q.a-b))
            lim=min(lim,max(0.,log((cb+sqrt(disc))/plus)))
        end
    end
    lo,hi=0.,lim
    for _ in 1:55
        mid=(lo+hi)/2
        (mid==lo || mid==hi) && break
        _polar_count!(req,:radial_iterations)
        vals=[_polar_numeric(req,q,mid,ct,st) for q in rows]
        k=argmax([v.value for v in vals])
        if vals[k].dr>0
            hi=mid
        else
            lo=mid
        end
    end
    radii=[lo,hi,lim]
    for q in rows
        q.kind=='D' && 0<q.d<lim && push!(radii,q.d)
    end
    value(r)=maximum(_polar_numeric(req,q,r,ct,st).value for q in rows)
    values=value.(radii)
    j=argmin(values)
    (;r=radii[j],value=values[j])
end

# In two dimensions a nearest point of conv(active gradients)+cone(normals)
# has a representation with at most three generators, including one objective.
# Enumerate its faces, solve the 0/1/2-dimensional least-squares problems,
# and retain the nonnegative fit with smallest residual. This is a local
# spectral weight estimate. Subsequent global bounds validate each weight
# combination independently with interval arithmetic on an entire cell.
function _polar_fit(req,rows,d)
    req.ledger.counts[:inner_iters]+=1
    k=:multiplier_fits
    req.ledger.counts[k]=get(req.ledger.counts,k,0)+1
    t0=req.ledger.clock()
    try
        r=Float64(norm(d))
        ct,st=r>0 ? (Float64(d[1])/r,Float64(d[2])/r) : (1.,0.)
        vals=[_polar_numeric(req,q,r,ct,st) for q in rows]
        top=maximum(v.value for v in vals)
        tol=max(1e-8,4sqrt(eps())*(1+abs(top)),sqrt(Float64(req.gap_abs))*0.1)
        active=findall(v->v.value>=top-tol,vals)
        cons=findall(v->abs(v.h)<=tol,vals)
        function vector(i,normal)
            v=vals[i]
            if iszero(r)
                q=rows[i]
                if normal
                    return q.b
                end
                # Limits at the base, taking zero in the distance subdifferential.
                s=q.kind=='C' ? q.lam : q.kind=='D' && q.d>0 ? q.lam/sinh(q.d) : 0.
                return q.g+s*q.b
            end
            ar,at=normal ? (v.hr,v.ht/r) : (v.dr,v.dt/r)
            [ct*ar-st*at,st*ar+ct*at]
        end
        m=length(rows)
        best=Inf; omega=zeros(m); mu=zeros(m)
        for anchor in active
            g=vector(anchor,false)
            ids=vcat([j for j in active if j!=anchor],[-j for j in cons])
            columns=[j>0 ? vector(j,false)-g : vector(-j,true) for j in ids]
            function trial!(indices)
                v=isempty(indices) ? Float64[] : if length(indices)==1
                    a=columns[indices[1]]
                    den=dot(a,a)
                    den>0 ? [-dot(a,g)/den] : [-1.]
                else
                    a,b=columns[indices[1]],columns[indices[2]]
                    det=a[1]*b[2]-a[2]*b[1]
                    abs(det)>eps()*norm(a)*norm(b) ?
                        [(-g[1]*b[2]+g[2]*b[1])/det,(-a[1]*g[2]+a[2]*g[1])/det] :
                        [-1.,-1.]
                end
                all(t->isfinite(t)&&t>=0,v) || return
                residual=copy(g); wa=1.
                for (h,t) in zip(indices,v)
                    ids[h]>0 && (wa-=t)
                    residual+=t*columns[h]
                end
                wa>=0 || return
                err=norm(residual)
                err<best || return
                best=err; fill!(omega,0.); fill!(mu,0.); omega[anchor]=wa
                for (h,t) in zip(indices,v)
                    j=ids[h]
                    j>0 ? (omega[j]=t) : (mu[-j]=t)
                end
            end
            trial!(Int[])
            for i in eachindex(ids)
                trial!((i,))
                for j in 1:i-1
                    trial!((j,i))
                end
            end
        end
        (;omega=_simplex(omega),mu)
    finally
        k=:multiplier_seconds
        req.ledger.times[k]=get(req.ledger.times,k,0.)+req.ledger.clock()-t0
    end
end

function _polar_rays(rows,R)
    # Float edges are exact dyadics. Exterior endpoints cover both true pi's;
    # explicit antipodal tangent rays and cap switches are candidate proposals.
    outer=nextfloat(Float64(pi))
    angles=collect(range(-outer,outer;length=13))
    rays=Tuple{Float64,Float64}[(cos(t),sin(t)) for t in angles]
    append!(rays,[(1.,0.),(-1.,0.),(0.,1.),(0.,-1.)])
    for q in rows
        for v in (q.b,q.g)
            n=norm(v); n>0 || continue
            ct,st=v./n
            append!(rays,[(ct,st),(-ct,-st),(-st,ct),(st,-ct)])
        end
        if q.kind=='H' && R>0
            n=norm(q.b); n>0 || continue
            angle=atan(q.b[2],q.b[1])
            for threshold in (-q.a,-q.a/tanh(R))
                abs(threshold)<=n || continue
                shift=acos(clamp(threshold/n,-1.,1.))
                for t in (angle+shift,angle-shift)
                    push!(rays,(cos(t),sin(t)))
                end
            end
        end
    end
    for (ct,st) in rays
        push!(angles,atan(st,ct))
    end
    sort!(unique!(angles)),unique(rays)
end

# Absolute dyadic directions enter the upper certificate unchanged. A cap
# root rounded outward is approached from the feasible radial side. This
# contraction is never used for a fixed-direction continuation.
function _polar_angle(d)
    all(iszero,d) && return BigFloat(0)
    iszero(d[2]) && d[1]<0 && return -BigFloat(pi)
    atan(d[2],d[1])
end

struct _PolarCandidate
    angle::BigFloat
    direction::NTuple{2,BigFloat}
    upper::BigFloat
end

# Angles increase and upper bounds strictly decrease in this archive. A
# smaller angle with an equally strong upper bound always wins whenever the
# later angle meets either requested gap. No endpoint, gradient, multiplier,
# or certificate graph is needed to make that comparison.
function _polar_remember!(candidates,req,ev,best_upper)
    first_live=1
    while first_live<=length(candidates) &&
            _gap(best_upper,candidates[first_live].upper)>req.gap_abs
        first_live+=1
    end
    first_live>1 && deleteat!(candidates,1:first_live-1)
    _gap(best_upper,ev.upper)<=req.gap_abs || return
    candidate=_PolarCandidate(_polar_angle(ev.direction),Tuple(ev.direction),ev.upper)
    i=searchsortedfirst(candidates,candidate;by=c->c.angle)
    i>1 && candidates[i-1].upper<=candidate.upper && return
    i<=length(candidates) && candidates[i].angle==candidate.angle &&
        candidates[i].upper<=candidate.upper && return
    j=i
    while j<=length(candidates) && candidates[j].upper>=candidate.upper
        j+=1
    end
    j>i && deleteat!(candidates,i:j-1)
    insert!(candidates,i,candidate)
    nothing
end

function _polar_propose!(state,candidates,req,rows,approx,ct,st,r,C,bits)
    isfinite(r) && r>0 || return
    d=BigFloat[r*ct,r*st]
    for shrink in (0.,8eps(),1e-12,1e-9)
        iszero(shrink) || _polar_count!(req,:feasibility_refinements)
        scaled=iszero(shrink) ? d : (1-BigFloat(shrink)).*d
        ev=_polar_evidence(req,rows,scaled,C,bits)
        isnothing(ev) && continue
        _polar_remember!(candidates,req,ev,min(state[].e.upper,ev.upper))
        if ev.upper<state[].e.upper
            state[]=(e=ev,fit=_polar_fit(req,approx,scaled))
        end
        return
    end
end

# Basic rectangle enclosure, convex radial support, and an interval
# mean-value bound. Any feasible point satisfies h<=0, hence adding
# nonnegative multiples of the constraints to a simplex average gives a
# global lower bound ON THIS RECTANGLE, irrespective of pullback convexity.
function _polar_cell(req,rows,fit,rl,rh,tl,th,C)
    rr=_polar_iv(rl,rh); tt=_polar_iv(tl,th)
    r0=rl+(rh-rl)/2; t0=tl+(th-tl)/2
    dr=rr-C(r0); dt=tt-C(t0)
    co,si=cos(tt),sin(tt)
    c0,s0=cos(C(t0)),sin(C(t0))
    whole=[_polar_terms(req,q,rr,co,si,C) for q in rows]
    any(z->IA.inf(z.h)>0,whole) && return typeof(rl)(Inf)
    ctr=[_polar_terms(req,q,C(r0),c0,s0,C) for q in rows]
    radial=[_polar_terms(req,q,C(r0),co,si,C) for q in rows]
    lower=maximum(max(IA.inf(a.value),IA.inf(f.value+f.dr*dr)) for (a,f) in zip(whole,radial))
    lv,lr,lt=C(0),C(0),C(0)
    for (i,(a,b)) in enumerate(zip(whole,ctr))
        # For a component's Taylor range the partials are from the full box.
        lower=max(lower,IA.inf(b.value+a.dr*dr+a.dt*dt))
        w=fit.weights[i]; mu=fit.normals[i]
        lv+=w*b.value; lr+=w*a.dr; lt+=w*a.dt
        if !_iszero(mu)
            lv+=mu*b.h; lr+=mu*a.hr; lt+=mu*a.ht
        end
    end
    max(lower,IA.inf(lv+lr*dr+lt*dt))
end

# Minimum heap of certified cell bounds. Cells above the incumbent can be
# discarded permanently (incumbents only decrease).
struct _PolarCell{T}
    lower::T
    rl::T
    rh::T
    tl::T
    th::T
end
function _polar_push!(heap,cell)
    push!(heap,cell); i=length(heap)
    while i>1
        j=i÷2
        heap[j].lower<=cell.lower && break
        heap[i]=heap[j]; i=j
    end
    heap[i]=cell
end
function _polar_pop!(heap)
    first=heap[1]; last=pop!(heap); isempty(heap) && return first
    i=1
    while 2i<=length(heap)
        j=2i
        j<length(heap) && heap[j+1].lower<heap[j].lower && (j+=1)
        last.lower<=heap[j].lower && break
        heap[i]=heap[j]; i=j
    end
    heap[i]=last
    first
end

function _polar_cast(q,::Type{T}) where T
    cv=v->IA.interval(T,IA.inf(v),IA.sup(v))
    (;kind=q.kind,g=cv.(q.g),eta=cv.(q.eta),a=cv(q.a),b=cv.(q.b),
        d=cv(q.d),lam=cv(q.lam),gb=cv(q.gb),ball=cv(q.ball))
end
function _polar_goal(req,ev,lower,rel)
    g=_gap(lower,ev.upper)
    g<=req.gap_abs && _relative_gap_ok(g,ev.upper,rel)
end

# Epsilon selection operates on the verified direction candidates. Each
# candidate must meet the same absolute and requested relative gaps against
# the final GLOBAL lower bound. The smallest eligible angle need not give
# the strongest upper bound (even when the exact minimizer is unique).
function _polar_selected(req,candidates,lower,rel,rows,approx,C,bits)
    for candidate in candidates
        _eu_remaining(req)
        _polar_goal(req,candidate,lower,rel) || continue
        direction=collect(candidate.direction)
        selected=_polar_evidence(req,rows,direction,C,bits)
        _eu_remaining(req)
        !isnothing(selected) && lower<=selected.upper && _polar_goal(req,selected,lower,rel) ||
            throw(DomainError(direction,"selected endpoint did not recertify"))
        fit=_polar_fit(req,approx,direction)
        _eu_remaining(req)
        return merge(selected,(;lower,omega=fit.omega,selection=:epsilon_smallest_angle,
            selected_angle=candidate.angle,elapsed=_eu_elapsed(req)))
    end
    throw(DomainError(lower,"no eligible verified polar candidate"))
end

function _polar_support_bound(req,rows,ws,radius,C)
    eta=[sum(w*q.eta[j] for (w,q) in zip(ws,rows)) for j in 1:2]
    n2=sum(abs2,eta)
    req.quadratic ? IA.inf(-C(req.beta)*n2/C(2)) : IA.inf(-C(radius)*sqrt(n2))
end

# Sharpen each cell's radial enclosure with an optimistic ORIGINAL angular
# coefficient. For H, divide by cosh(r)>0; for B solve the quadratic in
# exp(r). Lowering the coefficient can only enlarge the feasible segment.
function _polar_cap(rows,rl,rh,tl,th,C)
    theta=_polar_iv(tl,th)
    co,si=cos(theta),sin(theta)
    for q in rows
        if q.kind=='H'
            b=IA.inf(q.b[1]*co+q.b[2]*si)
            if b>0
                t=IA.sup(-q.a/C(b))
                if t<1
                    rh=min(rh,IA.sup(atanh(C(max(zero(t),t)))))
                end
            end
        elseif q.kind=='B'
            b=IA.inf(q.b[1]*co+q.b[2]*si)
            plus=_polar_floor(q.a+C(b),IA.inf(exp(-q.d)))
            cb=cosh(q.ball)
            # The denominator floor is valid for every actual direction, even
            # when the independently enclosed cosine coefficients overshoot.
            # Bound the discriminant separately using the actual coefficient.
            bi=q.b[1]*co+q.b[2]*si
            disc=_polar_floor(cb^2-q.a^2+bi^2,zero(b))
            rh=min(rh,IA.sup(log((cb+sqrt(disc))/plus)))
        end
    end
    rh
end

function _polar_search(req,rows,state,approx,R,C0,bits,rel,prior,zeroev,::Type{T}) where T
    C=x->_interval_constant(T,x)
    qrows=[_polar_cast(q,T) for q in rows]
    radius=IA.sup(C(R))
    isfinite(radius) || throw(DomainError(radius,"radius not representable"))
    initial_bound=_polar_support_bound(req,qrows,C.(state[].fit.omega),radius,C)
    isnothing(prior) || (initial_bound=max(initial_bound,IA.inf(C(prior.lower))))
    candidates=_PolarCandidate[]
    _polar_remember!(candidates,req,zeroev,state[].e.upper)
    _polar_remember!(candidates,req,state[].e,state[].e.upper)
    initial_lower=isnothing(prior) ? BigFloat(initial_bound) : max(BigFloat(initial_bound),prior.lower)
    if _polar_goal(req,state[].e,initial_lower,rel)
        return _polar_selected(req,candidates,initial_lower,rel,rows,approx,C0,bits)
    end
    angles,rays=_polar_rays(approx,Float64(R))
    visited=Set{Tuple{Float64,Float64}}()
    function propose(ct,st)
        (ct,st) in visited && return
        push!(visited,(ct,st))
        p=_polar_ray(req,approx,Float64(R),ct,st)
        _polar_propose!(state,candidates,req,rows,approx,ct,st,p.r,C0,bits)
    end
    for (ct,st) in rays
        propose(ct,st)
    end
    heap=_PolarCell{T}[]
    # Any simplex average of the base supports gives a global quadratic
    # (or compact linear) minorant over the whole tangent ball.
    boundweights=nothing
    cached=nothing
    function weights()
        fit=state[].fit
        if fit!==boundweights
            ws=C.(fit.omega)
            global_lb=max(initial_bound,_polar_support_bound(req,qrows,ws,radius,C))
            cached=(;weights=ws,normals=C.(fit.mu),global_lb)
            boundweights=fit
        end
        cached
    end
    pruned=zero(T)
    function add(rl,rh,tl,th,parent)
        _polar_count!(req,:angular_cells)
        _eu_remaining(req)
        rh=_polar_cap(qrows,rl,rh,tl,th,C)
        rh<rl && return
        fit=weights()
        lb=max(parent,fit.global_lb)
        if lb<state[].e.upper
            req.ledger.counts[:inner_iters]+=1
            lb=max(lb,_polar_cell(req,qrows,fit,rl,rh,tl,th,C))
        end
        isnan(lb) && throw(DomainError(lb,"indeterminate polar lower enclosure"))
        if lb>=state[].e.upper
            # This cell cannot improve the retained feasible incumbent.
            pruned=min(pruned,lb)
        else
            _polar_push!(heap,_PolarCell(lb,rl,rh,tl,th))
        end
        nothing
    end
    for i in 1:length(angles)-1
        add(zero(T),radius,T(angles[i]),T(angles[i+1]),T(-Inf))
    end
    while true
        _eu_remaining(req)
        raw=isempty(heap) ? pruned : min(pruned,first(heap).lower)
        # If every box is pruned at U, U itself is a valid lower bound.
        lower=min(state[].e.upper,BigFloat(raw))
        isnothing(prior) || (lower=max(lower,prior.lower))
        if _polar_goal(req,state[].e,lower,rel)
            return _polar_selected(req,candidates,lower,rel,rows,approx,C0,bits)
        end
        isempty(heap) && throw(DomainError(lower,"exhausted polar enclosure"))
        c=_polar_pop!(heap)
        # Tighten radial and angular scales together near an active minimizer.
        # Each newly bisected angle receives an original convex radial solve.
        wr=c.rh-c.rl; wt=c.th-c.tl
        if wr>max(T(0.125),c.rh)*wt
            mid=c.rl+wr/2
            c.rl<mid<c.rh || throw(DomainError(mid,"radial precision exhausted"))
            add(c.rl,mid,c.tl,c.th,c.lower)
            add(mid,c.rh,c.tl,c.th,c.lower)
        else
            mid=c.tl+wt/2
            c.tl<mid<c.th || throw(DomainError(mid,"angular precision exhausted"))
            mf=Float64(mid)
            propose(cos(mf),sin(mf))
            add(c.rl,c.rh,c.tl,mid,c.lower)
            add(c.rl,c.rh,mid,c.th,c.lower)
        end
    end
end

# At the symmetric origin the two roots are specified analytically, not
# inferred by comparing near ties. For r>1 the original fixed-radius minimum
# is Q(r)=r²/2-3c*r*coth(r); k(r)=coth(r)/r-csch(r)^2 is strictly decreasing.
function _polar_witness(req,rows,approx,C,bits,rel)
    _polar_count!(req,:radial_solves)
    c=tanh(C(1))
    signfun(r)=inv(r*tanh(r))-inv(sinh(r)^2)-inv(C(3)*c)
    lo,hi=BigFloat(1),BigFloat(4)
    IA.inf(signfun(C(lo)))>0 && IA.sup(signfun(C(hi)))<0 ||
        throw(DomainError((lo,hi),"symmetric root bracket"))
    for _ in 1:bits
        _eu_remaining(req); req.ledger.counts[:inner_iters]+=1
        _polar_count!(req,:radial_iterations)
        mid=(lo+hi)/2
        s=signfun(C(mid))
        if IA.inf(s)>0
            lo=mid
        elseif IA.sup(s)<0
            hi=mid
        else
            break
        end
    end
    T=typeof(IA.inf(c))
    bracket=IA.interval(T,lo,hi)
    lower=first(_bounds(bracket^2/C(2)-C(3)*c*bracket/tanh(bracket)))
    r=(lo+hi)/2
    s=r*tanh(BigFloat(1))/tanh(r)
    w=sqrt(r^2-s^2)
    d=[s,req.selection==:negative ? -w : w]
    # Materialize at at most the spatial endpoint precision. Both reflected
    # directions use identical positive inward factors.
    d=setprecision(BigFloat,min(bits,256)) do
        BigFloat.(d)
    end
    for shrink in (0.,8eps(),1e-12,1e-9)
        iszero(shrink) || _polar_count!(req,:feasibility_refinements)
        dd=(1-BigFloat(shrink)).*d
        ev=_polar_evidence(req,rows,dd,C,bits)
        isnothing(ev) && continue
        if _polar_goal(req,ev,lower,rel)
            fit=_polar_fit(req,approx,dd)
            return merge(ev,(;lower,omega=fit.omega,elapsed=_eu_elapsed(req),
                root_bracket=(lo,hi),selection=req.selection))
        end
    end
    throw(DomainError(d,"symmetric root enclosure unresolved"))
end

function _polar_solve(req,prior,rel)
    detail=""
    for (attempt,bits) in enumerate(unique([min(128,req.max_precision),
            (b for b in (256,512,1024) if b<=req.max_precision)...]))
        attempt>1 && _eu_call!(req.ledger,:fallback_calls)
        _eu_remaining(req)
        try
            result=interval_scope(bits) do C,T
                plane_feasible(req.p,req.x;bits) || throw(DomainError(req.x,"uncertified base"))
                rows=_polar_base(req,C,bits).rows
                approx=_polar_float.(rows)
                if req.p.diagnostic && req.quadratic && req.beta==1 && all(iszero,req.x)
                    return _polar_witness(req,rows,approx,C,bits,rel)
                end
                R=_polar_radius(req,rows,C)
                isfinite(R) || throw(DomainError(R,"unbounded polar enclosure"))
                zeroev=_polar_evidence(req,rows,zeros(BigFloat,2),C,bits)
                ev=isnothing(prior) || prior.upper>=0 ? zeroev :
                    _polar_evidence(req,rows,prior.direction,C,bits)
                isnothing(ev) && (ev=zeroev)
                state=Ref{Any}((e=ev,fit=_polar_fit(req,approx,ev.direction)))
                if iszero(R)
                    return merge(zeroev,(;lower=BigFloat(0),omega=state[].fit.omega,
                        selection=:epsilon_smallest_angle,selected_angle=BigFloat(0),elapsed=_eu_elapsed(req)))
                end
                # Machine intervals accelerate ordinary cells. The original
                # data and primal evidence are evaluated at the requested bits.
                celltype=attempt==1 && R<240 ? Float64 : T
                _polar_search(req,rows,state,approx,R,C,bits,rel,prior,zeroev,celltype)
            end
            _eu_remaining(req)
            result.lower<=result.upper || throw(DomainError(result.lower,"reversed polar bounds"))
            return result
        catch err
            (err isa DomainError || err isa OverflowError) || rethrow()
            detail=sprint(showerror,err)
        end
    end
    _eu_remaining(req)
    throw(ModelBudgetError(:fail_inner_certificate,"polar model gap unresolved: $detail"))
end

function plane_model(p::PlaneProblem,x,beta;quadratic=true,ledger=EuclideanLedger(),
        gap_abs=1e-7,gap_rel=0.,max_precision=1024,selection=:negative)
    beta>0 && isfinite(beta) && gap_abs>0 && gap_rel>=0 &&
        max_precision in (53,128,256,512,1024) && selection in (:negative,:positive) ||
        throw(ArgumentError("invalid plane model parameters"))
    quadratic || occursin('B',p.pattern) || throw(ArgumentError("a compact ball is required for CG"))
    length(x)==2 && all(isfinite,x) || throw(ArgumentError("invalid plane base point"))
    for key in _PLANE_WORK_COUNTERS
        get!(ledger.counts,key,0)
    end
    _eu_call!(ledger,:model_solves)
    started=ledger.clock()
    req=(;p,x=copy(x),beta,quadratic,ledger,gap_abs,max_precision,selection,started,
        spent=Ref(0.),deadline=started+ledger.inner_time_limit)
    try
        PlaneCertificate(req,_polar_solve(req,nothing,gap_rel))
    finally
        elapsed=ledger.clock()-started
        req.spent[]+=elapsed
        ledger.times[:model_seconds]+=elapsed
    end
end

function plane_refine!(c::PlaneCertificate;gap_rel=.01)
    _eu_balance(c)
    _polar_goal(c.request,c.evidence,c.lower,gap_rel) && return c
    _eu_continue(c) do req
        e=_polar_solve(req,c.evidence,gap_rel)
        c.evidence=merge(e,(lower=max(e.lower,c.lower),elapsed=_eu_elapsed(req)))
        c.request=req
        c
    end
end

function plane_direction_bounds(c::PlaneCertificate;bits=256)
    _eu_balance(c)
    bits<=c.precision && return c
    bits in (128,256,512,1024) && bits<=c.request.max_precision ||
        throw(ArgumentError("unsupported plane continuation precision"))
    _eu_continue(c) do req
        e=interval_scope(bits) do C,T
            rows=_polar_base(req,C,bits).rows
            _polar_evidence(req,rows,c.direction,C,bits)
        end
        isnothing(e) && throw(ModelBudgetError(:fail_inner_certificate,"unresolved fixed endpoint"))
        PlaneCertificate(req,merge(c.evidence,e,(;lower=c.lower,upper=min(c.upper,e.upper),
            value_lower=max(c.value_lower,e.value_lower),omega=c.omega,elapsed=_eu_elapsed(req))))
    end
end



