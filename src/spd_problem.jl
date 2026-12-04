const SPD_BOX_LOWER = .5
const SPD_BOX_UPPER = 2.
const SPD_FEASIBILITY_TOL = 1e-9
const SPD_ACTIVITY_TOL = 1e-6

"""Covariance data for the affine-invariant SPD cone. The Frobenius targets are Si."""
struct SPDProblem
    n::Int
    m::Int
    loss::Symbol
    base_id::Int
    C0::Matrix{Float64}
    Ci::Vector{Matrix{Float64}}
    Si::Vector{Matrix{Float64}}
    Xref::Matrix{Float64}
    lambda::Vector{Float64}
    seeds::Dict{String,String}
    starts::Vector{Vector{Float64}}
end

"""Frobenius-orthonormal coordinates: diagonal, then scaled upper triangle by column."""
function spd_pack(A::AbstractMatrix)
    n = size(A,1)
    size(A,2)==n || throw(DimensionMismatch("expected a square matrix"))
    out = Vector{Float64}(undef,n*(n+1)÷2)
    out[1:n] = diag(A)
    k = n
    for j in 2:n, i in 1:j-1
        out[k+=1] = sqrt(2.)*Float64(A[i,j])
    end
    out
end

function spd_unpack(v::AbstractVector,n::Integer=(isqrt(8length(v)+1)-1)÷2)
    n>0 && length(v)==n*(n+1)÷2 || throw(DimensionMismatch("invalid packed matrix size"))
    A = Matrix{Float64}(undef,n,n)
    for j in 1:n
        A[j,j] = v[j]
    end
    k = n
    for j in 2:n, i in 1:j-1
        A[i,j] = A[j,i] = Float64(v[k+=1])/sqrt(2.)
    end
    A
end

spd_point(x::AbstractVector) = BigFloat.(Float64.(x))
spd_point(X::AbstractMatrix) = spd_point(spd_pack(X))
spd_endpoint(x) = spd_point(x)

# Roundoff in congruences can break symmetry in the last bit.
_spd_symmetric(A) = Symmetric((A+A')/2)
_spd_eigenmatrix(e,values) = _spd_symmetric((e.vectors .* values')*e.vectors')
function _spd_eigen(A)
    e = eigen(Symmetric(A))
    first(e.values)>0 || throw(DomainError(first(e.values),"expected a positive definite matrix"))
    e
end
_spd_root(e) = _spd_eigenmatrix(e,sqrt.(e.values))
_spd_invroot(e) = _spd_eigenmatrix(e,1 ./ sqrt.(e.values))

"""Affine-invariant exponential at x along the whitened tangent direction d."""
function spd_step(x,d,t;bits=128)
    length(x)==length(d) || throw(DimensionMismatch("tangent and point dimensions differ"))
    (iszero(t) || all(iszero,d)) && return spd_point(x)
    B = _spd_root(_spd_eigen(spd_unpack(x)))
    V = eigen(Symmetric(spd_unpack(d)))
    spd_point(_spd_symmetric(B*_spd_eigenmatrix(V,exp.(Float64(t).*V.values))*B))
end

"""Whitened coordinates of the affine-invariant logarithm at x of y."""
function spd_log(x,y)
    x==y && return zeros(BigFloat,length(x))
    B = _spd_invroot(_spd_eigen(spd_unpack(x)))
    e = _spd_eigen(_spd_symmetric(B*spd_unpack(y)*B))
    spd_point(_spd_eigenmatrix(e,log.(e.values)))
end

function spd_transport(x,y,v)
    length(x)==length(y)==length(v) || throw(DimensionMismatch("transport dimensions differ"))
    x==y && return spd_point(v)
    e = _spd_eigen(spd_unpack(x))
    B,Binv = _spd_root(e),_spd_invroot(e)
    Y = spd_unpack(y)
    # If M = X^(-1/2) Y X^(-1/2), the ambient transport is conjugation by
    # X^(1/2) M^(1/2) X^(-1/2). In the two whitened frames its matrix Q is orthogonal.
    M = _spd_eigen(_spd_symmetric(Binv*Y*Binv))
    Q = _spd_invroot(_spd_eigen(Y))*B*_spd_root(M)
    spd_point(_spd_symmetric(Q*spd_unpack(v)*Q'))
end

function spd_spectral_pair(p,old_x,x,old_grad,new_grad,omega)
    w = Float64.(omega)
    s = -Float64.(spd_log(x,old_x))
    old = Float64.(spd_transport(old_x,x,Float64.(old_grad)*w))
    BigFloat(dot(s,s)),BigFloat(dot(s,Float64.(new_grad)*w-old))
end

_spd_violation(ev) = max(0.,SPD_BOX_LOWER-first(ev),last(ev)-SPD_BOX_UPPER)

function spd_activity(p::SPDProblem,x)
    ev = eigvals(Symmetric(spd_unpack(x,p.n)))
    (;eigenvalues=ev,lower_active=abs(first(ev)-SPD_BOX_LOWER)<=SPD_ACTIVITY_TOL,
      upper_active=abs(last(ev)-SPD_BOX_UPPER)<=SPD_ACTIVITY_TOL,max_violation=_spd_violation(ev))
end

function spd_feasible(p::SPDProblem,x;bits=128)
    length(x)==p.n*(p.n+1)÷2 && all(t -> isfinite(Float64(t)),x) &&
        spd_activity(p,x).max_violation<=SPD_FEASIBILITY_TOL
end

# The common outer engine consumes pairs. Both entries are the same evaluated
# Float64 value represented in BigFloat, with no rounding-error enclosure.
_spd_value_pair(t) = (BigFloat(t),BigFloat(t))
function spd_bounds(p::SPDProblem,x;bits=128,component=nothing,smooth=true,support=true)
    X = spd_unpack(x,p.n)
    indices = isnothing(component) ? (1:p.m) : (component:component)
    f,g = Tuple{BigFloat,BigFloat}[],Tuple{BigFloat,BigFloat}[]
    if smooth && p.loss==:likelihood
        factor = cholesky(Symmetric(X))
        logdetX = logdet(factor)
        for i in indices
            push!(f,_spd_value_pair(logdetX+tr(factor\p.Si[i])))
        end
    elseif smooth
        for i in indices
            push!(f,_spd_value_pair(sum(abs2,X-p.Si[i])/2))
        end
    end
    if support
        ev = eigvals(Symmetric(X))
        inside = _spd_violation(ev)<=SPD_FEASIBILITY_TOL
        distance = inside ? norm(log.(ev)) : Inf
        for i in indices
            push!(g,_spd_value_pair(inside ? p.lambda[i]*distance : Inf))
        end
    end
    (;smooth=f,support=g)
end

function spd_gradients(p::SPDProblem,x)
    X = spd_unpack(x,p.n)
    e = _spd_eigen(X)
    B = p.loss==:likelihood ? _spd_invroot(e) : _spd_root(e)
    hcat([spd_point(_spd_symmetric(p.loss==:likelihood ? I-B*S*B : B*(X-S)*B))
          for S in p.Si]...)
end

"""Distance-penalty gradients in the whitened frame, selecting zero at I."""
function spd_penalty_gradients(p::SPDProblem,x)
    e = _spd_eigen(spd_unpack(x,p.n))
    logs = log.(e.values)
    distance = norm(logs)
    u = iszero(distance) ? zeros(length(x)) : spd_pack(_spd_eigenmatrix(e,logs))/distance
    BigFloat.(u*p.lambda')
end

function spd_liu_info(p::SPDProblem,x;bits=128)
    # c(t)=B exp(tV) B, B=sqrt(X), ||V||_F=1. The logdet term is affine.
    # For likelihood, f''(0)=tr(B^-1 S B^-1 V^2) <= ||S||_2 / lower.
    # For Frobenius, f''(0)=||B V B||_F^2 + tr(B(X-S)B V^2).
    # Since V^2 is PSD of trace one, |f''| <= upper^2 + upper*(upper+||S||_2).
    # The box is geodesically convex, so this bound holds along every feasible segment.
    s = maximum(S -> eigmax(Symmetric(S)),p.Si)
    L = p.loss==:likelihood ? s/SPD_BOX_LOWER : 2SPD_BOX_UPPER^2+SPD_BOX_UPPER*s
    l = _parameter_float_up((101//100)*_exact_rational(max(1.,L)))
    (;L,l,f_evals=0,g_evals=0,matrix_norm_evals=p.m)
end

function _spd_checked_matrix(A,n)
    B = Matrix{Float64}(A)
    size(B)==(n,n) || throw(DimensionMismatch("invalid covariance dimensions"))
    all(isfinite,B) && issymmetric(B) && isposdef(Symmetric(B)) ||
        throw(ArgumentError("expected finite symmetric positive definite covariance data"))
    B
end

function SPDProblem(;Si,loss=:likelihood,base_id=0,C0=nothing,Ci=Si,Xref=nothing,
        lambda=.01 .* collect(eachindex(Si)),seeds=Dict{String,String}(),starts=Vector{Float64}[])
    loss = Symbol(loss)
    loss in (:likelihood,:frobenius) || throw(ArgumentError("invalid SPD loss"))
    m = length(Si)
    m>0 && length(Ci)==m && length(lambda)==m || throw(DimensionMismatch("SPD objective data"))
    all(t -> isfinite(t) && t>=0,lambda) || throw(ArgumentError("invalid penalty coefficient"))
    n = size(first(Si),1)
    identity = Matrix{Float64}(I,n,n)
    !isnothing(Xref) && Xref!=identity && throw(ArgumentError("SPD reference must be identity"))
    p = SPDProblem(n,m,loss,base_id,_spd_checked_matrix(isnothing(C0) ? identity : C0,n),
        [_spd_checked_matrix(C,n) for C in Ci],[_spd_checked_matrix(S,n) for S in Si],identity,
        Float64.(lambda),Dict{String,String}(seeds),[Float64.(s) for s in starts])
    all(x -> spd_feasible(p,x),p.starts) || throw(ArgumentError("infeasible archived SPD start"))
    p
end

function spd_instance(n,m,loss,base_id)
    n in (3,5) && m in (2,3) && base_id in 1:3 || throw(ArgumentError("unknown SPD instance"))
    seeds = Dict{String,String}()
    function rng_for(role;start_id=0)
        seed = protocol_seed(;family="spd",d=n,q="-",m,base_id,role,start_id)
        seeds[start_id==0 ? role : role*"_"*string(start_id)] = string(seed)
        Xoshiro(seed)
    end
    C0 = Diagonal(exp.(range(log(.25),log(3.);length=n)))
    B = sqrt(C0)
    Ci,Si = Matrix{Float64}[],Matrix{Float64}[]
    for i in 1:m
        # IID normal coefficients in the orthonormal symmetric basis are isotropic.
        H = spd_unpack(randn(rng_for("source_$i"),n*(n+1)÷2),n)
        C = Matrix(_spd_symmetric(B*exp(Symmetric(.15*H/norm(H)))*B))
        push!(Ci,C)
        Y = cholesky(Symmetric(C)).L*randn(rng_for("sample_$i"),n,100n)
        push!(Si,Matrix(_spd_symmetric(Y*Y'/(100n))))
    end
    starts = Vector{Float64}[]
    for j in 1:5
        rng = rng_for("start";start_id=j)
        # Column signs of a QR factor cancel in conjugating a diagonal matrix.
        Q = Matrix(qr(randn(rng,n,n)).Q)
        logevals = log(SPD_BOX_LOWER) .+ log(SPD_BOX_UPPER/SPD_BOX_LOWER).*rand(rng,n)
        push!(starts,spd_pack(_spd_symmetric(Q*Diagonal(exp.(logevals))*Q')))
    end
    SPDProblem(;Si,loss,base_id,C0,Ci,seeds,starts)
end

spd_starts(p::SPDProblem) = deepcopy(p.starts)

# Explicit rows preserve every stored entry through a standard JSON round trip.
_spd_rows(A) = [collect(r) for r in eachrow(A)]
_spd_from_rows(rows) = permutedims(hcat((Float64.(r) for r in rows)...))
function spd_data(p::SPDProblem)
    Dict{String,Any}("n"=>p.n,"m"=>p.m,"loss"=>string(p.loss),"base_id"=>p.base_id,
        "C0"=>_spd_rows(p.C0),"Ci"=>_spd_rows.(p.Ci),"Si"=>_spd_rows.(p.Si),
        "Xref"=>_spd_rows(p.Xref),"lambda"=>copy(p.lambda),"seeds"=>copy(p.seeds),
        "starts"=>spd_starts(p))
end

function spd_from_data(d)
    p = SPDProblem(;Si=_spd_from_rows.(d["Si"]),loss=d["loss"],base_id=d["base_id"],
        C0=_spd_from_rows(d["C0"]),Ci=_spd_from_rows.(d["Ci"]),Xref=_spd_from_rows(d["Xref"]),
        lambda=d["lambda"],seeds=d["seeds"],starts=d["starts"])
    p.n==d["n"] && p.m==d["m"] || throw(DimensionMismatch("inconsistent SPD archive dimensions"))
    p
end
