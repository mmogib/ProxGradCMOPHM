const EUCLIDEAN_INSTANCE_SEEDS = Dict(:JOS1=>1001, :FDS=>1002, :SD=>1003)
const EUCLIDEAN_START_SEEDS = Dict(:JOS1=>2001, :FDS=>2002, :SD=>2003)
_eu_name(name)=Symbol(uppercase(string(name)))

struct EuclideanProblem
    name::Symbol
    seed::Int
    lower::Vector{Float64}
    upper::Vector{Float64}
    B::Vector{Matrix{Float64}}
    delta_hat::Float64
    xhat::Vector{Float64}
    delta_original::Float64
    tau::Union{Nothing,Float64}
    delta::Float64
    weights::Matrix{Float64}         # columns are scalarizations of the original components
    inverse::Vector{Matrix{Float64}} # candidate/evaluation preconditioners
    inverse_norm::Vector{BigFloat}   # certified upper bounds on ||B^-1||_infty
    inverse_error::Vector{BigFloat}  # certified upper bounds on ||B^-1-D||_infty
end

function _eu_box(name)
    name==:JOS1 && return fill(-100.,100),fill(100.,100),2
    name==:FDS && return fill(-2.,5),fill(2.,5),3
    name==:SD && return [1.,sqrt(2.),sqrt(2.),1.],fill(3.,4),2
    throw(ArgumentError("unknown Euclidean problem $name"))
end

function _eu_inverse(B)
    # R = I-BD. The infinity-norm Neumann bound proves nonsingularity of
    # the *stored* B. An ordinary matrix product is sufficient here because
    # its n-term dot product roundoff is included in the residual enclosure.
    n=size(B,1)
    D=inv(B)
    BD=B*D
    all(isfinite,BD) && all(isfinite,D) || throw(ArgumentError("nonfinite inverse"))
    norm_bound,error_bound=interval_scope(128) do C,T
        unit=C(eps(Float64))
        gamma=C(n)*unit/(C(1)-C(n)*unit)
        # The underflow term also covers subnormal dot-product terms.
        product_error=gamma*C(n)*C(maximum(abs,B))*C(maximum(abs,D))+
            C(2n)*C(floatmin(Float64))
        residual=maximum(IA.sup(sum(abs(C(i==j)-C(BD[i,j])) for j=1:n)+
            C(n)*product_error) for i=1:n)
        residual<1 || throw(ArgumentError("cannot certify nonsingularity of stored B"))
        dnorm=maximum(IA.sup(sum(C(abs(D[i,j])) for j=1:n)) for i=1:n)
        nb=C(dnorm)/(C(1)-C(residual))
        IA.sup(nb),IA.sup(nb*C(residual))
    end
    D,norm_bound,error_bound
end

function _eu_problem(name,seed,lower,upper,B,delta_hat,xhat,original,tau,delta,weights)
    n=length(lower)
    name in keys(EUCLIDEAN_INSTANCE_SEEDS) || throw(ArgumentError("unknown Euclidean problem $name"))
    m=name==:FDS ? 3 : 2
    n>0 && length(B)==m && (name!=:SD || n==4) || throw(DimensionMismatch("Euclidean problem size"))
    all(b->size(b)==(n,n),B) && size(weights,1)==length(B) &&
        length(upper)==length(xhat)==n || throw(DimensionMismatch("Euclidean input"))
    all(b->all(isfinite,b),B) && all(isfinite,lower) && all(isfinite,upper) &&
        all(lower .< upper) && all(lower .<= xhat .<= upper) &&
        (name!=:SD || all(>(0),lower)) && isfinite(delta) && delta>=0 &&
        isfinite(original) && original>=0 && isfinite(delta_hat) && delta_hat>=0 &&
        (name==:JOS1 ? tau isa Real && isfinite(tau) && tau>0 : isnothing(tau)) &&
        size(weights,2)>0 && all(isfinite,weights) && all(>=(0),weights) &&
        all(w->isapprox(sum(w),1;atol=8eps(),rtol=0),eachcol(weights)) ||
        throw(ArgumentError("invalid Euclidean data"))
    factors=_eu_inverse.(B)
    EuclideanProblem(name,seed,lower,upper,B,delta_hat,xhat,original,tau,delta,weights,
        first.(factors),getindex.(factors,2),last.(factors))
end

function euclidean_instance(name;seed=EUCLIDEAN_INSTANCE_SEEDS[_eu_name(name)])
    name=_eu_name(name)
    lo,hi,m=_eu_box(name)
    n=length(lo)
    rng=StableRNG(seed)
    B=[rand(rng,n,n) for _=1:m]
    xhat=lo+(hi-lo).*rand(rng,n)
    delta_hat=.02+.08*rand(rng)
    original=delta_hat*norm(xhat)
    tau=name==:JOS1 ? norm(B[2]*fill(4/n,n),Inf) : nothing
    delta=isnothing(tau) ? original : min(original,.1*tau)
    _eu_problem(name,seed,lo,hi,B,delta_hat,xhat,original,tau,delta,Matrix{Float64}(I,m,m))
end

function euclidean_warmup_problem()
    B=[Matrix{Float64}(I,2,2) for _=1:2]
    _eu_problem(:JOS1,0,fill(-2.,2),fill(2.,2),B,.05,[1.,0.],.05,2.,.05,
        Matrix{Float64}(I,2,2))
end

function euclidean_starts(p::EuclideanProblem;count=100,seed=EUCLIDEAN_START_SEEDS[p.name])
    count isa Integer && count>=0 || throw(ArgumentError("invalid number of starting points"))
    rng=StableRNG(seed)
    [p.lower+(p.upper-p.lower).*rand(rng,length(p.lower)) for _=1:count]
end

function euclidean_scalarization(p::EuclideanProblem,weights)
    w=Float64.(weights)
    length(w)==length(p.B) && all(isfinite,w) && all(>=(0),w) &&
        isapprox(sum(w),1;atol=8eps(),rtol=0) || throw(ArgumentError("invalid scalarization weights"))
    EuclideanProblem(p.name,p.seed,p.lower,p.upper,p.B,p.delta_hat,p.xhat,p.delta_original,
        p.tau,p.delta,reshape(w,:,1),p.inverse,p.inverse_norm,p.inverse_error)
end

_eu_rows(a)=[collect(row) for row in eachrow(a)]
_eu_matrix(rows)=permutedims(reduce(hcat,[Float64.(r) for r in rows]))
function euclidean_data(p::EuclideanProblem)
    Dict{String,Any}("name"=>string(p.name),"seed"=>p.seed,"lower"=>copy(p.lower),"upper"=>copy(p.upper),
        "B"=>_eu_rows.(p.B),"delta_hat"=>p.delta_hat,"xhat"=>copy(p.xhat),
        "delta_original"=>p.delta_original,"tau"=>p.tau,"delta"=>p.delta,
        "delta_rule"=>p.name==:JOS1 ? "min(original,0.1*tau)" : "original",
        "weights"=>_eu_rows(p.weights))
end
function euclidean_from_data(d)
    _eu_problem(_eu_name(d["name"]),Int(d["seed"]),Float64.(d["lower"]),
        Float64.(d["upper"]),[_eu_matrix(b) for b in d["B"]],Float64(d["delta_hat"]),
        Float64.(d["xhat"]),Float64(d["delta_original"]),d["tau"],Float64(d["delta"]),
        _eu_matrix(d["weights"]))
end

# C converts each data constant before arithmetic, including sqrt(2).
function _eu_f(name,x,i,C)
    n=length(x)
    if name==:JOS1
        return sum((v-C(2(i-1)))^2 for v in x)/C(n)
    elseif name==:FDS
        i==1 && return sum(C(j)*(x[j]-C(j))^4 for j=1:n)/C(n^2)
        i==2 && return exp(sum(x)/C(n))+sum(v^2 for v in x)
        return sum(C(j*(n-j+1))*exp(-x[j]) for j=1:n)/C(n*(n+1))
    end
    b=sqrt(C(2))
    i==1 ? C(2)*x[1]+b*(x[2]+x[3])+x[4] :
        C(2)/x[1]+C(2)*b*(inv(x[2])+inv(x[3]))+C(2)/x[4]
end
function _eu_grad(name,x,i,C)
    n=length(x)
    name==:JOS1 && return [C(2)*(v-C(2(i-1)))/C(n) for v in x]
    if name==:FDS
        i==1 && return [C(4j)*(x[j]-C(j))^3/C(n^2) for j=1:n]
        i==2 && return fill(exp(sum(x)/C(n))/C(n),n)+C(2).*x
        return [-C(j*(n-j+1))*exp(-x[j])/C(n*(n+1)) for j=1:n]
    end
    b=sqrt(C(2))
    i==1 ? [C(2),b,b,C(1)] : -[C(2),C(2)*b,C(2)*b,C(2)]./(x.^2)
end

function _eu_mix(p,component,term,C)
    sum(C(p.weights[i,component])*term(i) for i in axes(p.weights,1) if p.weights[i,component]>0)
end
euclidean_smooth(p,x,k::Integer)=_eu_mix(p,k,i->_eu_f(p.name,x,i,eltype(x)),eltype(x))
euclidean_smooth(p,x)=[euclidean_smooth(p,x,k) for k in axes(p.weights,2)]
function euclidean_gradients(p,x)
    hcat([_eu_mix(p,k,i->_eu_grad(p.name,x,i,eltype(x)),eltype(x)) for k in axes(p.weights,2)]...)
end
function _eu_support_estimate(p,x,i)
    p.delta*sum(abs,transpose(p.inverse[i])*x)
end
function euclidean_support(p,x)
    bounds=euclidean_bounds(p,x;smooth=false).support
    T=eltype(x)<:BigFloat ? BigFloat : Float64
    [T((lo+hi)/2) for (lo,hi) in bounds]
end
function euclidean_values(p,x)
    all(p.lower .<= x .<= p.upper) || return fill(Inf,size(p.weights,2))
    euclidean_smooth(p,x)+euclidean_support(p,x)
end

function euclidean_lipschitz(p)
    interval_scope(128) do C,T
        n=length(p.lower)
        L=if p.name==:JOS1
            fill(C(2)/C(n),2)
        elseif p.name==:FDS
            [_interval_max([C(12j)*_interval_max((abs(C(p.lower[j])-C(j)),abs(C(p.upper[j])-C(j))))^2/C(n^2) for j=1:n]),
             C(2)+exp(sum(C.(p.upper))/C(n))/C(n),
             _interval_max([C(j*(n-j+1))*exp(-C(p.lower[j]))/C(n*(n+1)) for j=1:n])]
        else
            a=[C(2),C(2)*sqrt(C(2)),C(2)*sqrt(C(2)),C(2)]
            [C(0),_interval_max([C(2)*a[j]/C(p.lower[j])^3 for j=1:n])]
        end
        maximum(IA.sup(_eu_mix(p,k,i->L[i],C)) for k in axes(p.weights,2))
    end
end

# β=1 stopping and the supporting-plane proof both require exact-data
# support bounds. Repair the preconditioned B' solve once, then bound its
# remaining residual. The dot products used in the certificate itself are
# interval products, independent of candidate BLAS and inverse accuracy.
function _eu_support_enclosure(p,x,i,C)
    D=p.inverse[i]
    xx=BigFloat.(x)
    y=transpose(D)*xx
    r=xx-transpose(p.B[i])*y
    y+=transpose(D)*r
    product,error=_eu_product(transpose(p.B[i]),y,C)
    residual=sum(abs(C(x[j])-C(product[j])) for j in eachindex(x))+C(length(x))*error
    err=IA.sup(C(p.inverse_norm[i])*residual)
    value=sum(abs,C.(y))
    C(p.delta)*(value+IA.interval(BigFloat,-err,err))
end

function _eu_product(B,y::Vector{BigFloat},C)
    n=size(B,2)
    unit=C(eps(BigFloat))
    gamma=C(n)*unit/(C(1)-C(n)*unit)
    # Generic Julia GEMV evaluates each dot product in working BigFloat
    # precision. All input matrices here are exactly representable Float64.
    error=gamma*C(n)*C(maximum(abs,B))*C(maximum(abs,y))+C(2n)*C(floatmin(BigFloat))
    B*y,error
end

function euclidean_bounds(p,x;bits=128,component=nothing,smooth=true,support=true)
    cols=isnothing(component) ? axes(p.weights,2) : (component:component)
    interval_scope(bits) do C,T
        xx=C.(x)
        f=smooth ? [_bounds(_eu_mix(p,k,i->_eu_f(p.name,xx,i,C),C)) for k in cols] :
            Tuple{BigFloat,BigFloat}[]
        indices=[i for i in axes(p.weights,1) if any(k->p.weights[i,k]>0,cols)]
        g=if support
            raw=Dict(i=>_eu_support_enclosure(p,x,i,C) for i in indices)
            [_bounds(_eu_mix(p,k,i->raw[i],C)) for k in cols]
        else
            Tuple{BigFloat,BigFloat}[]
        end
        (; smooth=f,support=g)
    end
end

"""Data-only proof by exclusion of common sublevel sets. Each candidate upper
bound comes from an explicit box point. Interval arithmetic excludes every
cell from one component's sublevel set before a proof is returned."""
function euclidean_front_check(p)
    if p.name==:JOS1
        threshold=interval_scope(128) do C,T
            n=length(p.lower)
            maximum(IA.inf(abs(sum(C(b)*C(4)/C(n) for b in row))) for row in eachrow(p.B[2]))
        end
        return (passed=p.delta<threshold,method="origin subgradient test",
            evidence=(delta=p.delta,threshold_lower=string(threshold)))
    end
    m=length(p.B)
    # Use fixed grid values only to choose witnesses. Only directed bounds
    # at those particular points enter the proof, independent of selection.
    grid=[range(l,u;length=p.name==:SD ? 9 : 5) for (l,u) in zip(p.lower,p.upper)]
    best=fill(Inf,m)
    witnesses=[copy(p.lower) for i=1:m]
    for tuple in Iterators.product(grid...)
        x=collect(tuple)
        for i=1:m
            v=_eu_f(p.name,x,i,Float64)+_eu_support_estimate(p,x,i)
            if v<best[i]
                best[i]=v
                witnesses[i]=x
            end
        end
    end
    interval_scope(128) do C,T
        targets=[IA.sup(_eu_f(p.name,C.(witnesses[i]),i,C)+
            _eu_support_enclosure(p,witnesses[i],i,C)) for i=1:m]
        inverse_box=[C.(D).+Ref(IA.interval(T,-err,err)) for (D,err) in zip(p.inverse,p.inverse_error)]
        cells=0
        margin=BigFloat(Inf)
        pending=[(copy(p.lower),copy(p.upper))]
        while !isempty(pending) && cells<100_000
            lo,hi=pop!(pending)
            x=[IA.interval(T,l,u) for (l,u) in zip(lo,hi)]
            cells+=1
            separated=false
            for i=1:m
                # Drop the nonnegative support if the smooth lower bound
                # alone suffices. Otherwise enclose the inverse-matrix image.
                f=_eu_f(p.name,x,i,C)
                if IA.inf(f)<=targets[i]
                    terms=[sum(inverse_box[i][k,j]*x[k] for k in eachindex(x)) for j in eachindex(x)]
                    f+=C(p.delta)*sum(abs,terms)
                end
                gap=IA.inf(f-C(targets[i]))
                if gap>0
                    margin=min(margin,gap)
                    separated=true
                    break
                end
            end
            separated && continue
            j=argmax(hi-lo)
            mid=(lo[j]+hi[j])/2
            if !(lo[j]<mid<hi[j])
                return (passed=false,method="box sublevel exclusion",
                    evidence=(cells=cells,reason="overlapping witness sublevels"))
            end
            left=copy(hi); left[j]=mid
            right=copy(lo); right[j]=mid
            push!(pending,(lo,left),(right,hi))
        end
        (passed=isempty(pending),method="box sublevel exclusion",
            evidence=(cells=cells,margin=string(margin),targets=string.(targets),witnesses=witnesses))
    end
end
