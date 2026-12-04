# Translation of SLQP-GS v1.3, SQP/primal-QP variant, revision
# 56522426086b6ff98322b580e7cb97723e4b10bc. Copyright (C) 2021 Frank E. Curtis.
# The upstream MIT notice is retained in licenses/SLQPGS.txt.

const SQPGS_VERSION = "1.3-julia.1"
const SQPGS_DEFAULTS = (rho_init=0.1,rho_factor=0.5,epsilon_init=0.1,
    epsilon_factor=0.5,theta_init=0.1,theta_factor=0.8,update_tol=10.0,
    ls_suff_dec=1e-8,ls_factor=0.5,lbfgs_hist=10,lbfgs_tol=1e-6,
    epsilon_floor=1e-8,qp_feasibility_tol=1e-10,qp_check_tol=1e-8,
    qp_backend=:clarabel,qp_maxiter=200,
    upstream_revision="56522426086b6ff98322b580e7cb97723e4b10bc")

"""Portable Park–Miller stream; seeds are normalized to 1:2147483646."""
mutable struct SQPGSPortableRNG
    state::Int64
    draws::Int
    SQPGSPortableRNG(seed::Integer=1) = new(Int64(mod(big(seed)-1,2147483646)+1),0)
end
function sqpgs_uniform!(rng::SQPGSPortableRNG)
    rng.state=mod(16807rng.state,2147483647)
    rng.draws+=1
    rng.state/2147483647
end

"""Uniform ball displacement, using fresh Box–Muller pairs for each point.

An odd dimension discards the unused final normal. The radius uniform is drawn
after all normal pairs. This convention is also used by the MATLAB check driver.
"""
function sqpgs_ball!(rng::SQPGSPortableRNG,n::Integer,radius::Real)
    n>0 || throw(ArgumentError("ball dimension must be positive"))
    isfinite(radius) && radius>=0 || throw(ArgumentError("invalid ball radius"))
    u=Vector{Float64}(undef,n)
    for j in 1:2:n
        r=sqrt(-2log(sqpgs_uniform!(rng))); a=2pi*sqpgs_uniform!(rng)
        u[j]=r*cos(a)
        j<n && (u[j+1]=r*sin(a))
    end
    Float64(radius)*sqpgs_uniform!(rng)^(1/n).*u./norm(u)
end

struct _SQPGSTimeLimit <: Exception end
struct _SQPGSFailure <: Exception
    message::String
end
mutable struct _SQPGSWork{F,V,C,Q}
    callback::F
    value_callback::V
    clock::C
    qp_observer::Q
    deadline::Float64
    f_evals::Int
    g_evals::Int
    sampled_points::Int
    qp_solves::Int
    function_batches::Int
    gradient_batches::Int
    hessian_evals::Int
    diagnostics::Dict{Symbol,Any}
end
function _sqpgs_function(w,x,nI=nothing;value_only=false)
    _sqpgs_checkpoint(w)
    w.function_batches+=1
    if value_only && w.value_callback!==nothing
        w.f_evals+=1
        f,c=w.value_callback(copy(x))
        _sqpgs_checkpoint(w)
        f=Float64(f);c=Vector{Float64}(c)
        nI===nothing || length(c)==nI || throw(DimensionMismatch("SQP-GS trial value data"))
        (isfinite(f) || f==Inf) && all(t->isfinite(t) || t==Inf,c) ||
            throw(_SQPGSFailure("invalid trial callback values"))
        if !isfinite(f) || any(!isfinite,c)
            w.diagnostics[:nonfinite_trial_values]=get(w.diagnostics,:nonfinite_trial_values,0)+1
        end
        return (;f,c)
    end
    _sqpgs_eval(w,x,nI)
end
_sqpgs_remaining(w) = w.deadline-Float64(w.clock())
function _sqpgs_checkpoint(w)
    _sqpgs_remaining(w)>0 || throw(_SQPGSTimeLimit())
    nothing
end
function _sqpgs_eval(w,x,nI=nothing)
    _sqpgs_checkpoint(w)
    w.f_evals+=1
    w.g_evals+=1
    f,g,c,J=w.callback(copy(x))
    _sqpgs_checkpoint(w)
    n=length(x)
    length(g)==n && size(J)==(length(c),n) &&
        (nI===nothing || length(c)==nI) || throw(DimensionMismatch("SQP-GS callback data"))
    f=Float64(f); g=Vector{Float64}(g); c=Vector{Float64}(c); J=Matrix{Float64}(J)
    isfinite(f) && all(isfinite,g) && all(isfinite,c) && all(isfinite,J) ||
        throw(_SQPGSFailure("nonfinite callback data"))
    (f=f,g=g,c=c,J=J)
end
_sqpgs_violation(c) = sum(max(v,0.0) for v in c;init=0.0)
function _sqpgs_sample(w,x,base,pO,pI,epsilon,rng)
    n=length(x); ns=pO+sum(pI)
    points=Matrix{Float64}(undef,n,1+ns); points[:,1]=x
    # Upstream generates every point before evaluating any sampled gradient.
    for j in 1:ns
        _sqpgs_checkpoint(w)
        points[:,1+j]=x+sqpgs_ball!(rng,n,epsilon)
    end
    G=Matrix{Float64}(undef,n,1+pO); G[:,1]=base.g
    JI=[Matrix{Float64}(undef,n,1+p) for p in pI]
    w.gradient_batches+=1
    for k in eachindex(pI); JI[k][:,1]=base.J[k,:]; end
    mark=1
    for j in 1:pO
        q=_sqpgs_eval(w,points[:,mark+j],length(pI)); w.sampled_points+=1
        G[:,1+j]=q.g
    end
    mark+=pO
    for k in eachindex(pI)
        for j in 1:pI[k]
            q=_sqpgs_eval(w,points[:,mark+j],length(pI)); w.sampled_points+=1
            JI[k][:,1+j]=q.J[k,:]
        end
        mark+=pI[k]
    end
    (G=G,JI=JI,points=points)
end
function _sqpgs_qp(w,H,base,samples,rho)
    _sqpgs_checkpoint(w)
    n=length(base.g); ni=length(base.c); no=size(samples.G,2)
    nr=no+sum(size(a,2) for a in samples.JI;init=0); nv=n+1+ni
    A=zeros(nr,nv); rhs=zeros(nr)
    A[1:no,1:n]=transpose(samples.G); A[1:no,n+1].=-1; rhs[1:no].=-base.f
    row=no
    for k in 1:ni
        rows=row+1:row+size(samples.JI[k],2)
        A[rows,1:n]=transpose(samples.JI[k]); A[rows,n+1+k].=-1
        rhs[rows].=-base.c[k]; row=last(rows)
    end
    # Nonnegative cone slacks encode A*v<=rhs and the auxiliary lower bounds.
    A=vcat(sparse(A),sparse(1:ni,n+2:nv,fill(-1.0,ni),ni,nv))
    rhs=vcat(rhs,zeros(ni))
    P=spzeros(nv,nv); P[1:n,1:n]=triu(H)
    cost=vcat(zeros(n),rho,ones(ni))
    if w.qp_observer!==nothing
        w.qp_observer((;event=:problem,qp_index=w.qp_solves+1,n_primary=n,
            H=copy(H),cost=copy(cost),A=Matrix(A),b=copy(rhs),base_f=base.f,
            base_c=copy(base.c),rho))
    end
    reference=vcat(zeros(n),base.f,max.(base.c,0.))
    q=_sqpgs_qp_candidate(w,H,cost,A,rhs,n;feasible_primal=reference)
    if w.qp_observer!==nothing
        w.qp_observer((;event=:candidate,qp_index=w.qp_solves,status="SOLVED",
            primal=copy(q.primal),dual=copy(q.dual),iterations=q.diagnostics[:qp_iteration_count]))
    end
    (d=q.primal[1:n],lambda=q.dual[1:nr],primal=q.primal,diagnostics=q.diagnostics)
end
function _sqpgs_hessian(s,y,epsilon)
    setprecision(BigFloat,256) do
        H=Matrix{BigFloat}(I,size(s,1),size(s,1))
        for j in axes(s,2)
            sj=view(s,:,j); yj=view(y,:,j)
            # Keep the original Float64 pair-acceptance rule and history order.
            # Only evaluation of the accepted BFGS update uses extra precision.
            if norm(sj)<=1e3epsilon && norm(yj)<=1e3epsilon &&
                    dot(sj,yj)>SQPGS_DEFAULTS.lbfgs_tol*epsilon^2
                sb=BigFloat.(sj);yb=BigFloat.(yj);Hs=H*sb
                H-=Hs*Hs'/dot(sb,Hs)
                H+=yb*yb'/dot(sb,yb)
            end
        end
        H
    end
end
_sqpgs_observe(observer,event) = observer===nothing ? nothing : observer(event)

"""Solve the inequality-only SQP/primal-QP variant of SLQP-GS v1.3.

`value_gradient_callback(x)` returns `(f,g,c,J)` at one point. `g` is a vector,
`J[k,:]` is the gradient of `c[k]`, and constraints are `c <= 0`. Equality
constraints, SLP, and dual subproblems are deliberately unsupported. The smooth
objective default is `pO=0`; each constraint defaults to `2length(x0)` independent
samples. The callback is invoked separately for every component's sample even
though it returns all components together. Callback exceptions propagate.

`observer(event)` receives immutable named tuples containing copied trace data.
Only `code == :SUCCESS` is feasible stationary; other endpoints are ineligible.
`f_evals` counts all callbacks and `g_evals` the gradient callbacks. Original-style
function/gradient batch counters are available separately in `counters`.
Function batches (initialization, Armijo trials, and accepted or null updates)
are counted without an evaluation limit. Native iteration and time limits apply.
Primal QPs use the pinned Clarabel backend with independently checked duals.
Optional `value_callback(x) -> (f,c)` is used only for Armijo trials, matching
the reference value/gradient separation. Positive infinite trial values are
rejected by backtracking; accepted and sampled gradient data must remain finite.
"""
function sqpgs_solve(value_gradient_callback,x0; pO::Integer=0,pI=nothing,pE=Int[],
        kwargs...)
    setprecision(BigFloat,256) do
        _sqpgs_solve(value_gradient_callback,x0;pO,pI,pE,kwargs...)
    end
end

function _sqpgs_solve(value_gradient_callback,x0; pO::Integer=0,pI=nothing,pE=Int[],
        stat_tol=1e-6,ineq_tol=1e-10,iter_max::Integer=1000,seconds=Inf,clock=time,
        seed::Integer=1,observer=nothing,value_callback=nothing,qp_observer=nothing)
    isempty(pE) || throw(ArgumentError("SQP-GS supports nE=0 only"))
    pO>=0 || throw(ArgumentError("pO must be nonnegative"))
    iter_max>=0 || throw(ArgumentError("iter_max must be nonnegative"))
    isfinite(stat_tol) && stat_tol>0 && isfinite(ineq_tol) && ineq_tol>=0 ||
        throw(ArgumentError("invalid SQP-GS tolerance"))
    seconds>=0 && !isnan(seconds) || throw(ArgumentError("invalid SQP-GS time budget"))
    x=Vector{Float64}(x0)
    !isempty(x) && all(isfinite,x) || throw(ArgumentError("initial point must be finite and nonempty"))
    start=Float64(clock()); deadline=start+Float64(seconds)
    w=_SQPGSWork(value_gradient_callback,value_callback,clock,qp_observer,deadline,0,0,0,0,0,0,0,Dict{Symbol,Any}())
    rng=SQPGSPortableRNG(seed); p=SQPGS_DEFAULTS
    rho=p.rho_init; epsilon=p.epsilon_init; theta=p.theta_init
    k=0; phi_red=Inf; violation=Inf; phi=Inf; f=NaN; kkt=Inf; current_kkt=Inf; iterate_kkt=Inf
    result(code) = (x=copy(x),code=code,iterations=k,f_evals=w.f_evals,g_evals=w.g_evals,
        qp_solves=w.qp_solves,sampled_points=w.sampled_points,violation=violation,f=f,
        phi_red=phi_red,epsilon=epsilon,rho=rho,theta=theta,kkt=iterate_kkt,
        uniform_draws=rng.draws,random_state=rng.state,
        elapsed=max(0.0,Float64(clock())-start),
        counters=(function_batches=w.function_batches,gradient_batches=w.gradient_batches,
            hessian_evals=w.hessian_evals,callback_evals=w.f_evals,qp_solves=w.qp_solves,
            sampled_points=w.sampled_points),diagnostics=copy(w.diagnostics))
    try
        base=_sqpgs_function(w,x)
        pI=pI===nothing ? fill(2length(x),length(base.c)) : Int.(pI)
        length(pI)==length(base.c) && all(>=(0),pI) ||
            throw(ArgumentError("pI must have one nonnegative count per inequality"))
        samples=_sqpgs_sample(w,x,base,pO,pI,epsilon,rng)
        f=base.f; violation=_sqpgs_violation(base.c); phi=rho*f+violation
        H=Matrix{Float64}(I,length(x),length(x))
        s=zeros(length(x),p.lbfgs_hist); y=similar(s); fill!(y,0)
        xprevious=copy(x); gradprevious=zeros(length(x))
        while true
            _sqpgs_checkpoint(w)
            if max(phi_red,epsilon)<=stat_tol
                return result(violation<=ineq_tol ? :SUCCESS : :INFEASIBLE_STATIONARY)
            end
            k>=iter_max && return result(:MAXITER_REACHED)
            qp=_sqpgs_qp(w,H,base,samples,rho)
            d=qp.d; lambdaO=qp.lambda[1:1+pO]
            lambdaI=Vector{Vector{Float64}}(); row=1+pO
            grad=samples.G*lambdaO
            last_sign=0.0; last_complementarity=0.0; linear_violation=0.0
            for j in eachindex(pI)
                li=qp.lambda[row+1:row+1+pI[j]]; push!(lambdaI,li); row+=1+pI[j]
                grad+=samples.JI[j]*li
                # The original KKT approximation uses only the last sample here.
                last_sign=max(last_sign,max(0,-last(li)))
                last_complementarity=max(last_complementarity,abs(base.c[j]*last(li)))
                linear_violation+=maximum(max.(base.c[j].+samples.JI[j]'*d,0))
            end
            current_kkt=max(norm(grad,Inf),maximum(max.(base.c,0);init=0.0),
                last_sign,last_complementarity)
            kkt=min(kkt,current_kkt)
            iterate_kkt=kkt
            dHd=dot(d,H*d)
            phi_red=phi-linear_violation-maximum(rho.*(f .+samples.G'*d))-0.5dHd
            _sqpgs_observe(observer,(event=:qp,iteration=k,x=copy(x),f=f,c=copy(base.c),
                G=copy(samples.G),JI=deepcopy(samples.JI),samples=copy(samples.points),
                H=copy(H),d=copy(d),dHd=dHd,lambdaO=copy(lambdaO),lambdaI=deepcopy(lambdaI),
                gradient=copy(grad),kkt=kkt,current_kkt=current_kkt,phi=phi,phi_red=phi_red,
                rho=rho,epsilon=epsilon,theta=theta,diagnostics=qp.diagnostics))
            null_step=phi_red<=p.update_tol*epsilon^2
            if null_step
                if epsilon>p.epsilon_floor
                    epsilon*=p.epsilon_factor
                    kkt=Inf
                end
                if violation>theta; rho*=p.rho_factor
                else; theta*=p.theta_factor
                end
            end
            # Deliberately retain cached phi when rho changes, as in upstream.
            _sqpgs_observe(observer,(event=:parameters,iteration=k,null_step=null_step,
                epsilon=epsilon,rho=rho,theta=theta,phi=phi,phi_red=phi_red))
            alpha=null_step ? 0.0 : 1.0
            if !null_step
                while alpha>=eps(Float64)
                    trial=_sqpgs_function(w,x+alpha*d,length(pI);value_only=true)
                    trialphi=rho*trial.f+_sqpgs_violation(trial.c)
                    accepted=trialphi-phi<=-p.ls_suff_dec*alpha*max(dHd,0)
                    _sqpgs_observe(observer,(event=:trial,iteration=k,alpha=alpha,
                        x=x+alpha*d,phi=trialphi,accepted=accepted))
                    accepted && break
                    alpha*=p.ls_factor
                end
            end
            xnew=x+alpha*d
            newbase=_sqpgs_function(w,xnew,length(pI))
            newsamples=_sqpgs_sample(w,xnew,newbase,pO,pI,epsilon,rng)
            if k>0
                s[:,2:end]=s[:,1:end-1]; y[:,2:end]=y[:,1:end-1]
                # This lag is intentional: use the point before the current step.
                s[:,1]=x-xprevious; y[:,1]=grad-gradprevious
                H=_sqpgs_hessian(s,y,epsilon); w.hessian_evals+=1
            end
            xprevious=copy(x); gradprevious=copy(grad)
            x=xnew; base=newbase; samples=newsamples
            f=base.f; violation=_sqpgs_violation(base.c); phi=rho*f+violation
            k+=1
            _sqpgs_observe(observer,(event=:iterate,iteration=k,x=copy(x),f=f,c=copy(base.c),
                alpha=alpha,null_step=null_step,epsilon=epsilon,rho=rho,theta=theta,
                phi=phi,H=copy(H),s=copy(s),y=copy(y),violation=violation))
        end
    catch err
        err isa _SQPGSTimeLimit && return result(:MAXTIME_REACHED)
        if err isa _SQPGSFailure
            w.diagnostics[:failure]=err.message
            return result(:QP_ERROR)
        end
        rethrow()
    finally
        # The adapter records retained native/sample work here even if its own
        # callback budget check raised an exception before a result was returned.
        _sqpgs_observe(observer,(event=:finished,iterations=k,f_evals=w.f_evals,
            g_evals=w.g_evals,qp_solves=w.qp_solves,sampled_points=w.sampled_points,
            uniform_draws=rng.draws,random_state=rng.state,
            counters=(function_batches=w.function_batches,gradient_batches=w.gradient_batches,
                hessian_evals=w.hessian_evals,callback_evals=w.f_evals)))
    end
end
