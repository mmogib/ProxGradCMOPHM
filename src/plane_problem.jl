const PLANE_PATTERNS = ("DC","DH","DB","CH","CB","HB","DCH","DCB","DHB","CHB")

"""Original spatial chart data. A half-plane is defined by its offset and angle."""
struct PlaneProblem
    pattern::String
    loss::Symbol
    base_id::Int
    diagnostic::Bool
    anchors::Vector{Vector{Float64}}
    centers::Vector{Vector{Float64}}
    kappa::Vector{Float64}
    lambda::Vector{Float64}
    h::Vector{Float64}
    theta::Vector{Float64}
    radius::Vector{Float64}
    seeds::Dict{String,String}
    anchor_redraws::Vector{Int}
    starts::Vector{Vector{Float64}}
end

function PlaneProblem(;pattern,anchors,loss=:squared,base_id=0,diagnostic=false,
        centers=[zeros(2) for _ in anchors],kappa=ones(length(anchors)),
        lambda=zeros(length(anchors)),h=zeros(length(anchors)),theta=zeros(length(anchors)),
        radius=fill(1.25,length(anchors)),seeds=Dict{String,String}(),
        anchor_redraws=zeros(Int,length(anchors)),starts=Vector{Float64}[])
    pat = String(pattern)
    (diagnostic ? pat=="HH" : pat in PLANE_PATTERNS) || throw(ArgumentError("invalid plane pattern"))
    loss = Symbol(loss)
    loss in (:squared,:cauchy) || throw(ArgumentError("invalid plane loss"))
    m = length(pat)
    all(v -> length(v)==m,(anchors,centers,kappa,lambda,h,theta,radius,anchor_redraws)) ||
        throw(DimensionMismatch("plane objective data"))
    spatial(v) = [Float64.(collect(x)) for x in v]
    a,b,s = spatial(anchors),spatial(centers),spatial(starts)
    for v in (a,b,s)
        all(x -> length(x)==2 && all(isfinite,x),v) || throw(ArgumentError("invalid spatial chart"))
    end
    all(v -> all(isfinite,v),(kappa,lambda,h,theta,radius)) && all(>(0),kappa) &&
        all(>=(0),lambda) && all(>=(0),radius) && all(>=(0),anchor_redraws) ||
        throw(ArgumentError("invalid plane coefficients"))
    diagnostic && !(loss==:squared && kappa==[1.,1.5] && h==[1.,1.] &&
        iszero(theta) && a==[[sinh(3.),0.],[sinh(2.),0.]]) &&
        throw(ArgumentError("invalid symmetric two-minimizer parameters"))
    PlaneProblem(pat,loss,Int(base_id),diagnostic,a,b,Float64.(kappa),Float64.(lambda),
        Float64.(h),Float64.(theta),Float64.(radius),Dict{String,String}(seeds),
        Int.(anchor_redraws),s)
end

function _plane_anchor(p,i,C)
    # The two-minimizer anchors are exact expressions, including in certificates.
    p.diagnostic ? [sinh(C(4-i)),C(0)] : C.(p.anchors[i])
end

function _plane_normal(p,i,C)
    h,t = C(p.h[i]),C(p.theta[i])
    [cosh(h)*cos(t),cosh(h)*sin(t),sinh(h)]
end

_plane_cross(x,y) = x[1]*y[2]-x[2]*y[1]
_plane_time(x) = sqrt(one(x[1])+x[1]^2+x[2]^2)

# Rationalize cosh(d)-1. The determinant term avoids subtracting two huge
# squared norms for a long trial whose anchor remains near the origin.
function _plane_coshm1(x,a)
    ds = x-a
    all(_iszero,ds) && return zero(ds[1])
    prod = _plane_time(x)*_plane_time(a)
    ab = _dot(x,a)
    if _upper(ab)<0 && _lower(prod)>2
        return _nonnegative(prod-ab-one(prod))
    end
    det = maximum(t->_upper(abs(t)),ds) < maximum(t->_upper(abs(t)),a) ?
        _plane_cross(x,ds) : _plane_cross(x,a)
    _nonnegative((ds[1]^2+ds[2]^2+det^2)/(one(prod)+prod+ab))
end

function _plane_dist(x,a)
    cm = _plane_coshm1(x,a)
    two = _two(cm)
    two*asinh(sqrt(cm/two))
end

function _plane_slack(p,x,i,C)
    if p.pattern[i]=='H'
        n = _plane_normal(p,i,C)
        return n[1]*x[1]+n[2]*x[2]-n[3]*_plane_time(x)
    elseif p.pattern[i]=='B'
        return _plane_coshm1(x,C.(p.centers[i]))-C(2)*sinh(C(p.radius[i])/C(2))^2
    end
    C(0)
end

function _plane_penalty(p,x,i,C)
    kind = p.pattern[i]
    if kind in ('D','C')
        iszero(p.lambda[i]) && return C(0)
        cm = _plane_coshm1(x,C.(p.centers[i]))
        return C(p.lambda[i])*(kind=='D' ? C(2)*asinh(sqrt(cm/C(2))) : cm)
    end
    slack = _plane_slack(p,x,i,C)
    _upper(slack)<=0 && return C(0)
    _lower(slack)>0 && return C(Inf)
    throw(DomainError(slack,"indicator feasibility unresolved"))
end

function _plane_loss(p,x,i,C)
    d = _plane_dist(x,_plane_anchor(p,i,C))
    C(p.kappa[i])*(p.loss==:squared ? d^2/C(2) : log1p(d^2))
end

# Lorentz inner products of the frame columns with a-x. This is the frame
# representation of sinh(d) times the unit tangent from x toward a.
function _plane_toward(x,a)
    v = a-x
    tx = _plane_time(x)
    dt = _dot(v,a+x)/(_plane_time(a)+tx)
    v+x*(_dot(x,v)/(one(tx)+tx)-dt)
end

function _plane_grad(p,x,i,C)
    a = _plane_anchor(p,i,C)
    d = _plane_dist(x,a)
    factor = -C(p.kappa[i])/_sinhc(d)
    p.loss==:cauchy && (factor *= C(2)/(one(d)+d^2))
    factor*_plane_toward(x,a)
end

function _plane_subgrad(p,x,i,C)
    kind = p.pattern[i]
    (kind in ('H','B') || iszero(p.lambda[i])) && return [C(0),C(0)]
    b = C.(p.centers[i])
    z = -C(p.lambda[i])*_plane_toward(x,b)
    kind=='C' && return z
    all(_iszero,x-b) && return [C(0),C(0)]
    d = _plane_dist(x,b)
    if _lower(d)<=0
        # An interval chart may straddle the cusp. Every component of a
        # selected distance subgradient is bounded by its Lipschitz constant.
        T = typeof(_lower(d))
        return fill(IA.interval(T,-p.lambda[i],p.lambda[i]),2)
    end
    z/sinh(d)
end

"""Transient step with the original geodesic and its stored spatial endpoint."""
struct PlaneTrial{A} <: AbstractVector{BigFloat}
    base::Vector{BigFloat}
    direction::Vector{BigFloat}
    alpha::A
    spatial::Vector{BigFloat}
end
Base.size(x::PlaneTrial) = size(x.spatial)
Base.getindex(x::PlaneTrial,i::Int) = x.spatial[i]
Base.IndexStyle(::Type{<:PlaneTrial}) = IndexLinear()
_plane_copy_scalar(x::BigFloat) = x
_plane_copy_scalar(x::Real) = BigFloat(x)
plane_point(x) = [_plane_copy_scalar(t) for t in x]
plane_endpoint(x) = plane_point(x)

function plane_step(x,d,t;bits=256)
    length(x)==length(d)==2 || throw(DimensionMismatch())
    setprecision(BigFloat,bits) do
        base,v = plane_point(x),plane_point(d)
        PlaneTrial(base,v,t,hyperbolic_exp(base,v,BigFloat(t)))
    end
end

_plane_charts(x,C) = (C.(x),)
function _plane_charts(x::PlaneTrial,C)
    exact = hyperbolic_exp(C.(x.base),C.(x.direction),C(x.alpha))
    rounded = C.(x.spatial)
    all(IA.isguaranteed,exact) && all(IA.isguaranteed,rounded) ||
        throw(ArgumentError("unguaranteed exponential endpoint"))
    # These are two points. Their coordinate box also contains unrelated
    # points, which can lie outside an oblique or curved domain boundary.
    (exact,rounded)
end

function plane_feasible(p,x;bits=128)
    length(x)==2 && all(isfinite,x) || return false
    p.pattern=="DC" && return true
    interval_scope(bits) do C,T
        all(_plane_charts(x,C)) do s
            all(eachindex(p.pattern)) do i
                v = _plane_slack(p,s,i,C)
                IA.isguaranteed(v) && _upper(v)<=0
            end
        end
    end
end

function _plane_support_bound(p,s,i,C)
    if p.pattern[i] in ('H','B')
        slack = _plane_slack(p,s,i,C)
        IA.isguaranteed(slack) || throw(ArgumentError("unguaranteed indicator bound"))
        _lower(slack)>0 && return (BigFloat(Inf),BigFloat(Inf))
        _upper(slack)<=0 || throw(DomainError(slack,"indicator feasibility unresolved"))
        return (BigFloat(0),BigFloat(0))
    end
    _bounds(_plane_penalty(p,s,i,C))
end

function _plane_value_hull(f,charts)
    bounds = map(f,charts)
    minimum(first,bounds),maximum(last,bounds)
end

function plane_bounds(p,x;bits=128,component=nothing,smooth=true,support=true)
    indices = isnothing(component) ? eachindex(p.pattern) : (component:component)
    interval_scope(bits) do C,T
        charts = _plane_charts(x,C)
        f = smooth ? [_plane_value_hull(s->_bounds(_plane_loss(p,s,i,C)),charts)
                      for i in indices] : Tuple{BigFloat,BigFloat}[]
        g = support ? [_plane_value_hull(s->_plane_support_bound(p,s,i,C),charts)
                      for i in indices] : Tuple{BigFloat,BigFloat}[]
        (;smooth=f,support=g)
    end
end

function plane_gradients(p,x)
    s = plane_point(x)
    hcat([_plane_grad(p,s,i,BigFloat) for i in eachindex(p.pattern)]...)
end
function plane_subgradients(p,x)
    p.pattern=="DC" || throw(ArgumentError("finite subgradient method requires DC"))
    s = plane_point(x)
    hcat([_plane_grad(p,s,i,BigFloat)+_plane_subgrad(p,s,i,BigFloat) for i in 1:2]...)
end

function plane_spectral_pair(p,old_x,new_x,old_grad,new_grad,omega)
    x,y = plane_point(old_x),plane_point(new_x)
    w = BigFloat.(omega)
    old = hyperbolic_frame(x)*(old_grad*w)
    new = hyperbolic_frame(y)*(new_grad*w)
    d = -hyperbolic_log(y,x)
    change = new-hyperbolic_transport(x,y,old)
    _lorentz_dot(d,d),_lorentz_dot(d,change)
end

function plane_liu_info(p,x;bits=256)
    m = length(p.pattern)
    L = if p.loss==:cauchy
        2BigFloat(maximum(p.kappa))
    else
        v = plane_bounds(p,x;bits)
        interval_scope(bits) do C,T
            E = sum(C(v.smooth[i][2])+C(v.support[i][2]) for i in 1:m)
            da = [asinh(sqrt(_sq(_plane_anchor(p,i,C)))) for i in 1:m]
            D = C(minimum(_upper(da[i]+sqrt(C(2)*E/C(p.kappa[i]))) for i in 1:m))
            function slope(i)
                kind = p.pattern[i]
                kind=='D' && return C(p.lambda[i])
                kind=='C' || return C(0)
                db = asinh(sqrt(_sq(C.(p.centers[i]))))
                C(p.lambda[i])*sinh(D+db)
            end
            A = C(minimum(_upper(C(p.kappa[i])*(D+da[i])+slope(i)) for i in 1:m))
            maximum(1:m) do i
                # t*coth(t) increases for t>=0.
                t = C(_upper(D+C(2)*A+da[i]))
                _upper(C(p.kappa[i])*(_iszero(t) ? C(1) : t/tanh(t)))
            end
        end
    end
    l = _parameter_float_up((101//100)*_exact_rational(max(1,L)))
    cost = p.loss==:squared ? m : 0
    (;L,l,f_evals=cost,g_evals=cost)
end

_plane_angle(rng) = (2rand(rng)-1)*pi
function _plane_draw_spatial(rng,lo,hi)
    r = lo+(hi-lo)*rand(rng)
    t = _plane_angle(rng)
    sinh(r)*[cos(t),sin(t)]
end

function _plane_rng!(p,role;start_id="-")
    seed = protocol_seed(;family="plane_"*string(p.loss),d=2,q="-",m=length(p.pattern),
        pattern=p.pattern,base_id=p.base_id,role,start_id)
    key = start_id=="-" ? role : role*"_"*string(start_id)
    p.seeds[key] = string(seed)
    Xoshiro(seed)
end

# The initial feasible interval along a ray contains zero. All bisection lower
# endpoints are certified in the original defining data, including the angles.
function _plane_start_cap(p,angle)
    interval_scope(128) do C,T
        e = [cos(C(angle)),sin(C(angle))]
        constraints = filter(i -> p.pattern[i] in ('H','B'),collect(eachindex(p.pattern)))
        isempty(constraints) && return 2.5
        function inside(r)
            s = sinh(C(r))*e
            all(i -> _upper(_plane_slack(p,s,i,C))<=0,constraints)
        end
        lo,hi = 0.,2.5
        inside(hi) && return hi
        for _ in 1:54
            mid = (lo+hi)/2
            inside(mid) ? (lo=mid) : (hi=mid)
        end
        lo
    end
end

function _plane_generate_starts!(p)
    push!(p.starts,zeros(2))
    for j in 2:5
        rng = _plane_rng!(p,"start";start_id=j)
        t = _plane_angle(rng)
        cap = _plane_start_cap(p,t)
        r = if j in (2,3)
            bound = j==2 ? min(.4,cap) : cap
            2asinh(sqrt(rand(rng))*sinh(bound/2))
        else
            (j==4 ? .9 : .99)*cap
        end
        x = sinh(r)*[cos(t),sin(t)]
        plane_feasible(p,x) || error("generated start fails certified domain membership")
        push!(p.starts,x)
    end
end

function plane_instance(pattern,loss,base_id)
    pat = String(pattern)
    base_id in 1:3 || throw(ArgumentError("unknown plane base instance"))
    p = PlaneProblem(;pattern=pat,loss,base_id,anchors=[zeros(2) for _ in pat])
    for i in eachindex(pat)
        kind = pat[i]
        weights = _plane_rng!(p,"weights_"*string(i))
        p.kappa[i] = .5+1.5rand(weights)
        setrng = _plane_rng!(p,"set_"*string(i))
        if kind in ('D','C')
            p.centers[i] = _plane_draw_spatial(setrng,.25,1.5)
            p.lambda[i] = .05+.45rand(weights)
        elseif kind=='H'
            p.theta[i] = _plane_angle(setrng)
            p.h[i] = .5+.5rand(setrng)
        else
            p.centers[i] = _plane_draw_spatial(setrng,0.,.25)
        end
        anchors = _plane_rng!(p,"anchor_"*string(i))
        while true
            a = _plane_draw_spatial(anchors,.75,2.5)
            outside = !(kind in ('H','B')) || interval_scope(128) do C,T
                _lower(_plane_slack(p,C.(a),i,C))>0
            end
            if outside
                p.anchors[i] = a
                break
            end
            p.anchor_redraws[i] += 1
        end
    end
    _plane_generate_starts!(p)
    p
end

function plane_two_minimizer()
    PlaneProblem(;pattern="HH",anchors=[[sinh(3.),0.],[sinh(2.),0.]],
        kappa=[1.,1.5],h=[1.,1.],diagnostic=true,starts=[zeros(2)])
end

plane_starts(p) = deepcopy(p.starts)

function _plane_project_half(p,j,a)
    n = _plane_normal(p,j,BigFloat)
    s = _plane_slack(p,a,j,BigFloat)
    s<=0 && return copy(a)
    (a-s*n[1:2])/sqrt(1+s^2)
end

function _plane_project_ball(p,j,a)
    b,r = BigFloat.(p.centers[j]),BigFloat(p.radius[j])
    d = _plane_dist(a,b)
    d<=r && return copy(a)
    (sinh(d-r)*b+sinh(r)*a)/sinh(d)
end

function _plane_project_corner(p,hi,bi,a)
    h,t = BigFloat(p.h[hi]),BigFloat(p.theta[hi])
    n = [cos(t),sin(t)]
    e = [-n[2],n[1]]
    foot = sinh(h)*n
    b = BigFloat.(p.centers[bi])
    # Boundary chart y(s)=foot*cosh(s)+e*sinh(s), with time cosh(h)*cosh(s).
    A = _plane_time(b)*cosh(h)-dot(b,foot)
    B = dot(b,e)
    middle = atanh(B/A)
    offset = acosh(cosh(BigFloat(p.radius[bi]))/sqrt(A^2-B^2))
    candidates = [foot*cosh(s)+e*sinh(s) for s in (middle-offset,middle+offset)]
    candidates[argmin([_plane_dist(y,a) for y in candidates])]
end

"""Data-only projection of each indicator objective's anchor onto the common domain."""
function plane_projection_checks(p)
    setprecision(BigFloat,256) do
        hs,bs = findall(==('H'),collect(p.pattern)),findall(==('B'),collect(p.pattern))
        faces = sort(vcat(hs,bs))
        result = Dict{String,Any}[]
        for i in faces
            a = _plane_anchor(p,i,BigFloat)
            feasible(y,indices) = all(j -> _plane_slack(p,y,j,BigFloat)<=0,indices)
            y = if feasible(a,faces)
                a
            elseif !isempty(hs) && feasible(_plane_project_half(p,first(hs),a),bs)
                _plane_project_half(p,first(hs),a)
            elseif !isempty(bs) && feasible(_plane_project_ball(p,first(bs),a),hs)
                _plane_project_ball(p,first(bs),a)
            else
                _plane_project_corner(p,only(hs),only(bs),a)
            end
            slacks = [_plane_slack(p,y,j,BigFloat) for j in eachindex(p.pattern)]
            tol = sqrt(eps(BigFloat))*max(1,_plane_time(y))
            all(j -> slacks[j]<=tol,faces) || error("infeasible intersection projection")
            active = filter(j -> abs(slacks[j])<=tol,faces)
            # The face classification uses the high-precision construction.
            # Report residuals of the spatial coordinates actually archived.
            point = Float64.(y)
            stored = BigFloat.(point)
            residuals = [Float64(_plane_slack(p,stored,j,BigFloat)) for j in eachindex(p.pattern)]
            push!(result,Dict("objective"=>i,"active"=>active,"point"=>point,
                "signed_slacks"=>residuals,"distance"=>Float64(_plane_dist(a,y))))
        end
        result
    end
end

function plane_data(p)
    Dict{String,Any}("pattern"=>p.pattern,"loss"=>string(p.loss),"base_id"=>p.base_id,
        "diagnostic"=>p.diagnostic,"anchors"=>deepcopy(p.anchors),"centers"=>deepcopy(p.centers),
        "exact_axial_anchor_radii"=>(p.diagnostic ? [3,2] : nothing),
        "kappa"=>copy(p.kappa),"lambda"=>copy(p.lambda),"h"=>copy(p.h),"theta"=>copy(p.theta),
        "radius"=>copy(p.radius),"seeds"=>copy(p.seeds),"anchor_redraws"=>copy(p.anchor_redraws),
        "starts"=>plane_starts(p),"projections"=>plane_projection_checks(p))
end

function plane_from_data(d)
    p = PlaneProblem(;pattern=d["pattern"],loss=Symbol(d["loss"]),base_id=d["base_id"],
        diagnostic=d["diagnostic"],anchors=d["anchors"],centers=d["centers"],kappa=d["kappa"],
        lambda=d["lambda"],h=d["h"],theta=d["theta"],radius=d["radius"],seeds=d["seeds"],
        anchor_redraws=d["anchor_redraws"],starts=d["starts"])
    d["exact_axial_anchor_radii"]==(p.diagnostic ? [3,2] : nothing) ||
        throw(ArgumentError("inconsistent analytic anchor definition"))
    all(x -> plane_feasible(p,x),p.starts) || throw(ArgumentError("infeasible archived start"))
    plane_projection_checks(p)==d["projections"] || throw(ArgumentError("inconsistent archived projection"))
    p
end
