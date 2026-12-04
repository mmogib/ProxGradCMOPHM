"""A canonical hyperbolic spatial chart and a flat point. Time is never independent data."""
struct ProductPoint{T<:AbstractFloat}
    s::Vector{T}
    z::Vector{T}
    function ProductPoint{T}(s,z) where {T<:AbstractFloat}
        !isempty(s) && !isempty(z) || throw(ArgumentError("empty product factor"))
        all(isfinite,s) && all(isfinite,z) || throw(ArgumentError("nonfinite point"))
        new{T}(Vector{T}(s),Vector{T}(z))
    end
end
ProductPoint(s::AbstractVector,z::AbstractVector) =
    ProductPoint{promote_type(eltype(s),eltype(z))}(s,z)

struct ProductDirection{T<:AbstractFloat}
    xi::Vector{T}
    w::Vector{T}
end
ProductDirection(xi,w) = begin
    T=promote_type(eltype(xi),eltype(w))
    ProductDirection{T}(Vector{T}(xi),Vector{T}(w))
end

_dot(a,b) = sum(a[j]*b[j] for j in eachindex(a))
_sq(a) = _dot(a,a)
_lower(x::Real) = x
_upper(x::Real) = x
_lower(x::IA.Interval) = IA.inf(x)
_upper(x::IA.Interval) = IA.sup(x)
_mid(x::Real) = x
_mid(x::IA.Interval) = IA.mid(x)
_zero(x) = zero(x)
_two(x) = one(x)+one(x)
_iszero(x::Real) = iszero(x)
_iszero(x::IA.Interval) = iszero(IA.inf(x)) && iszero(IA.sup(x))
_nonnegative(x::Real) = x>=0 ? x : throw(DomainError(x,"negative squared distance"))
_exact_rational(x::Real)=Rational{BigInt}(x)
_exact_rational(x::BigFloat)=setprecision(BigFloat,precision(x)) do
    Rational{BigInt}(x)
end
function _nonnegative(x::IA.Interval{T}) where T
    IA.sup(x)>=0 || throw(DomainError(x,"invalid distance enclosure"))
    IA.interval(T,max(zero(T),IA.inf(x)),IA.sup(x))
end

hyperbolic_point(s) = vcat(s,sqrt(one(first(s))+_sq(s)))
function hyperbolic_frame(s)
    o=one(first(s)); t=sqrt(o+_sq(s))
    [((i==j ? o : zero(o))+s[i]*s[j]/(o+t)) for i in eachindex(s),j in eachindex(s)] |>
        top->vcat(top,permutedims(s))
end

function _chord_squared(s,a)
    ts=sqrt(one(first(s))+_sq(s)); ta=sqrt(one(first(a))+_sq(a))
    ds=s-a
    dt=_dot(ds,s+a)/(ts+ta)
    _nonnegative(_sq(ds)-dt^2)
end
function hyperbolic_distance(s,a)
    chi=_chord_squared(s,a)
    _iszero(chi) && return zero(chi)
    two=_two(chi)
    two*asinh(sqrt(chi)/two)
end

function _sinhc(r::Real)
    iszero(r) ? one(r) : sinh(r)/r
end
function _sinhc(r::IA.Interval{T}) where T
    if IA.inf(r)<=0<=IA.sup(r)
        # sinh(r)/r is even and increasing for r>=0; its limit is exactly one.
        b=max(abs(IA.inf(r)),abs(IA.sup(r)))
        iszero(b) && return IA.interval(T,1)
        p=IA.interval(T,b); bound=sinh(p)/p
        return IA.interval(T,1,IA.sup(bound))
    end
    sinh(r)/r
end
hyperbolic_exp_origin(v) = _sinhc(sqrt(_sq(v)))*v

function hyperbolic_exp(s,xi,alpha=one(first(xi)))
    all(_iszero,xi) && return copy(s)
    a=alpha*xi; r=sqrt(_sq(a))
    y=hyperbolic_point(s); B=hyperbolic_frame(s)
    u=[_dot(view(B,i,:),a) for i in axes(B,1)]
    # Stable cosh(r)-1; only spatial coordinates define the new point.
    two=_two(r); cm1=two*sinh(r/two)^2
    [s[j]+cm1*s[j]+_sinhc(r)*u[j] for j in eachindex(s)]
end

function hyperbolic_log(s,a)
    chi=_chord_squared(s,a)
    _iszero(chi) && return fill(zero(first(s)),length(s)+1)
    two=_two(chi); r=two*asinh(sqrt(chi)/two)
    factor = if _lower(chi)<=0
        # exp(-r)<=r/sinh(r)<=1, avoiding division by an interval containing zero.
        T=typeof(IA.inf(chi))
        IA.interval(T,IA.inf(exp(-r)),one(T))
    else
        r/sinh(r)
    end
    ys=hyperbolic_point(s); ya=hyperbolic_point(a)
    ds=a-s
    dt=_dot(ds,s+a)/(ya[end]+ys[end])
    diff=vcat(ds,dt)
    factor*(diff-(chi/two)*ys)
end

"""Parallel transport an ambient tangent vector along the unique geodesic."""
function hyperbolic_transport(s,a,u)
    length(s)==length(a)==length(u)-1 || throw(DimensionMismatch())
    all(iszero,s-a) && return copy(u)
    ys=hyperbolic_point(s); ya=hyperbolic_point(a)
    ds=a-s
    dt=_dot(ds,s+a)/(ya[end]+ys[end])
    # <a,u>_L=<a-s,u>_L because u is tangent at s. The denominator
    # 1-<s,a>_L is 2+chord_squared/2 and never approaches zero.
    two=_two(first(s))
    coefficient=(_dot(ds,view(u,1:length(s)))-dt*u[end])/
        (two+_chord_squared(s,a)/two)
    u+coefficient*(ys+ya)
end

function _dyadic_float(r::Rational{BigInt})
    ispow2(denominator(r)) || throw(ArgumentError("flat interpolation must be dyadic"))
    p=max(128,ndigits(abs(numerator(r));base=2)+2)
    setprecision(BigFloat,p) do
        BigFloat(r)
    end
end
function product_step(x::ProductPoint,xi,w,alpha; bits=256)
    length(x.s)==length(xi) && length(x.z)==length(w) || throw(DimensionMismatch())
    s=setprecision(BigFloat,bits) do
        hyperbolic_exp(BigFloat.(x.s),BigFloat.(xi),BigFloat(alpha))
    end
    z=[_dyadic_float(_exact_rational(x.z[j])+
         _exact_rational(alpha)*_exact_rational(w[j])) for j in eachindex(w)]
    ProductPoint(s,z)
end

_interval_constant(T,x)=IA.interval(T,x)
function _interval_constant(T,x::Rational)
    # Julia 1.10 constructs BigFloat(Rational, mode) by rounding numerator
    # and denominator in the same direction. That is not a directed quotient.
    # Enclose both integers separately, then use interval division.
    ratio=IA.interval(BigFloat,numerator(x))/IA.interval(BigFloat,denominator(x))
    T===BigFloat && return ratio
    IA.interval(T,T(IA.inf(ratio),RoundDown),T(IA.sup(ratio),RoundUp))
end
function interval_scope(f::Function,bits::Int)
    bits in (53,128,256,512,1024) || throw(ArgumentError("unsupported certificate precision"))
    setprecision(BigFloat,max(128,bits)) do
        T=bits==53 ? Float64 : BigFloat
        f(v->_interval_constant(T,v),T)
    end
end
function _bounds(x::IA.Interval)
    IA.isguaranteed(x) || throw(ArgumentError("non-guaranteed interval"))
    lo,hi=IA.inf(x),IA.sup(x)
    isfinite(lo) && isfinite(hi) && lo<=hi || throw(DomainError(x,"invalid enclosure"))
    (lo isa BigFloat ? lo : BigFloat(lo),hi isa BigFloat ? hi : BigFloat(hi))
end
_negate_bound(x::BigFloat)=setprecision(BigFloat,precision(x)) do
    -x
end
_negate_bound(x::Real)=-x
