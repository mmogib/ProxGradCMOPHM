import NLopt

const SPD_ORACLE_VERSION = "1.0.0"
const SPD_ORACLE_DEFAULTS = (xtol_rel=1e-7, xtol_abs=1e-8, ftol_abs=1e-9,
    constraint_tol=1e-10, maxeval=4000, initial_step=.1)

"""Local numerical solution of the SPD epigraph. Value pairs hold the computed value."""
struct SPDLocalModel{E}
    evidence::E
end
Base.getproperty(c::SPDLocalModel,k::Symbol) =
    k === :evidence ? getfield(c,k) : getproperty(getfield(c,:evidence),k)
Base.propertynames(c::SPDLocalModel,private::Bool=false) = (:evidence,propertynames(c.evidence)...)

const _SPD_COUNTERS = (:spd_candidate_checks,:spd_feasibility_rejections,:spd_warm_attempts,
    :spd_warm_restorations,:spd_warm_halvings,:spd_warm_wins,:spd_warm_ties,:spd_extra_seed_calls,
    :spd_native_calls,:spd_fit_iterations,:spd_local_fits,:spd_constraint_evals,
    :spd_model_component_evals,:spd_seed_setup_time_limits)
_spd_count!(req,key,n=1) = _euclidean_count!(req.ledger.counts,key,n)

function _spd_remaining(req)
    now = req.ledger.clock()
    remaining = req.ledger.started+req.ledger.time_limit-now
    remaining > 0 || throw(ModelBudgetError(:fail_time,"SPD run deadline reached"))
    model_remaining = req.deadline-now
    model_remaining > 0 || throw(ModelBudgetError(:fail_inner_time,"SPD model deadline reached"))
    min(model_remaining,remaining)
end

# Native constraint callbacks share a base square root and evaluate one symmetric
# eigensystem for all distance penalties and both extremal eigenvalue constraints.
function _spd_native_terms(req,v)
    Y = Symmetric(req.root * exp(Symmetric(spd_unpack(v))) * req.root)
    ev = eigvals(Y)
    _spd_count!(req,:spd_model_component_evals,req.p.m)
    delta = req.gradients' * v + req.p.lambda * norm(log.(ev)) - req.base_g
    (;delta,lo=first(ev),hi=last(ev))
end

function _spd_native_solve(req,seed,seconds;observer=nothing)
    start_time = req.ledger.clock()
    n = length(seed)
    opt = NLopt.Opt(:LN_COBYLA,n+1)
    # For feasible X,Y, eig(X^(-1/2)YX^(-1/2)) lies between 1/4 and 4.
    # Loose containing coordinate bounds keep exp finite on native trial points.
    radius = sqrt(req.p.n)*log(4.)+1.
    NLopt.lower_bounds!(opt,[fill(-radius,n);-Inf])
    NLopt.upper_bounds!(opt,[fill(radius,n);Inf])
    NLopt.xtol_rel!(opt,req.settings.xtol_rel)
    NLopt.xtol_abs!(opt,req.settings.xtol_abs)
    NLopt.ftol_abs!(opt,req.settings.ftol_abs)
    NLopt.maxeval!(opt,req.settings.maxeval)
    NLopt.initial_step!(opt,req.settings.initial_step)
    function objective(z,unused)
        isnothing(observer) || observer((;kind=:objective,z=copy(z)))
        _spd_count!(req,:inner_iters)
        z[end]+(req.quadratic ? sum(abs2,view(z,1:n))/(2*req.beta) : 0.)
    end
    function constraints!(out,z,unused)
        _spd_count!(req,:spd_constraint_evals)
        a = _spd_native_terms(req,view(z,1:n))
        out[1:req.p.m] .= a.delta .- z[end]
        out[end-1] = SPD_BOX_LOWER-a.lo
        out[end] = a.hi-SPD_BOX_UPPER
        isnothing(observer) || observer((;kind=:constraints,z=copy(z),out=copy(out)))
        nothing
    end
    NLopt.min_objective!(opt,objective)
    NLopt.inequality_constraint!(opt,constraints!,fill(req.settings.constraint_tol,req.p.m+2))
    t = all(iszero,seed) ? 0. : maximum(_spd_native_terms(req,seed).delta)
    remaining = min(_spd_remaining(req),seconds-(req.ledger.clock()-start_time))
    remaining <= 0 && return nothing
    NLopt.maxtime!(opt,remaining)
    _,z,code = NLopt.optimize(opt,[seed;t])
    isnothing(observer) || observer((;kind=:returned,z=copy(z),code))
    (;direction=z[1:n],code)
end

# Independent of epigraph t, solver termination flags and native callback
# intermediates. Reconstruct the represented endpoint through the outer geometry.
function _spd_evidence(req,v)
    d = Float64.(v)
    length(d)==length(req.x) && all(isfinite,d) || return nothing
    try
        y = spd_step(req.x,d,1.)
        activity = spd_activity(req.p,y)
        activity.max_violation <= SPD_FEASIBILITY_TOL || return nothing
        _spd_count!(req,:support_evals,req.p.m)
        g = Float64.(first.(spd_bounds(req.p,y;smooth=false,support=true).support))
        slopes = req.gradients' * d
        gd = g-req.base_g
        delta = slopes+gd
        value = maximum(delta)+(req.quadratic ? dot(d,d)/(2*req.beta) : 0.)
        isfinite(value) || return nothing
        (;direction=BigFloat.(d),value=BigFloat(value),deltas=BigFloat.(delta),
            smooth_slopes=_spd_value_pair.(slopes),g_deltas=_spd_value_pair.(gd),
            delta_bounds=_spd_value_pair.(delta),base_g_bounds=_spd_value_pair.(req.base_g),
            endpoint_g_bounds=_spd_value_pair.(g),
            endpoint_support=BigFloat.(g),endpoint=y)
    catch err
        err isa Union{DomainError,ArgumentError,OverflowError,LinearAlgebra.LAPACKException} || rethrow()
        nothing
    end
end

function _spd_restore(req,warm)
    _spd_count!(req,:spd_warm_attempts)
    d = Float64.(warm isa Function ? warm() : warm)
    length(d)==length(req.x) && all(isfinite,d) || throw(
        ModelBudgetError(:fail_inner_local,"invalid transported SPD direction"))
    halvings = 0
    while true
        _spd_remaining(req)
        # A ray outside the diameter cannot be feasible. This avoids taking
        # an overflowing exponential during restoration of a very large seed.
        if norm(d) <= sqrt(req.p.n)*log(4.)+1.
            y = spd_step(req.x,d,1.)
            spd_activity(req.p,y).max_violation <= SPD_FEASIBILITY_TOL && return d
        end
        iszero(halvings) && _spd_count!(req,:spd_warm_restorations)
        _spd_count!(req,:spd_warm_halvings)
        d .*= .5
        halvings += 1
    end
end

# Jacobian of D -> X^(1/2) exp(D) X^(1/2) in orthonormal symmetric
# coordinates. The divided difference has its continuous derivative on a
# repeated eigenvalue. This same Jacobian pulls back the box normals.
function _spd_endpoint_jacobian(req,d)
    E = eigen(Symmetric(spd_unpack(d)))
    s,U = E.values,E.vectors
    divided = map(Iterators.product(s,s)) do (a,b)
        a==b ? exp(a) : exp(min(a,b))*expm1(abs(a-b))/abs(a-b)
    end
    basis = Matrix{Float64}(I,length(d),length(d))
    columns = map(eachcol(basis)) do e
        H = U' * spd_unpack(e) * U
        spd_pack(req.root * U * (divided .* H) * U' * req.root)
    end
    hcat(columns...)
end

function _spd_normal_blocks(J,E)
    blocks = UnitRange{Int}[]
    columns = Vector{Float64}[]
    for (face,sign) in ((SPD_BOX_LOWER,-1.),(SPD_BOX_UPPER,1.))
        U = E.vectors[:,abs.(E.values .- face) .<= SPD_ACTIVITY_TOL]
        k = size(U,2)
        k==0 && continue
        q = k*(k+1)÷2
        push!(blocks,length(columns)+1:length(columns)+q)
        for e in eachcol(Matrix{Float64}(I,q,q))
            push!(columns,sign .* (J' * spd_pack(U * spd_unpack(e) * U')))
        end
    end
    N = isempty(columns) ? zeros(size(J,2),0) : hcat(columns...)
    (;N,blocks)
end

function _spd_psd_projection(x)
    length(x)==1 && return max.(x,0.)
    E = eigen(Symmetric(spd_unpack(x)))
    spd_pack(E.vectors * Diagonal(max.(E.values,0.)) * E.vectors')
end

# Fit the local first-order residual over active simplex weights and positive
# semidefinite face multipliers, including repeated extremal eigenvalues. At
# Y=I the distance subgradient ranges over the unit Frobenius ball. A linear
# minimization step over (w,z), ||z|| <= dot(lambda,w), picks one vertex of
# the simplex and its corresponding extreme subgradient; exact line search
# keeps the joint constraint feasible. This estimate is used by the BB rule.
function _spd_fit(req,c)
    _spd_count!(req,:spd_local_fits)
    d = Float64.(c.direction)
    E = eigen(Symmetric(spd_unpack(c.endpoint)))
    J = _spd_endpoint_jacobian(req,d)
    penalties = req.p.lambda
    dist = norm(log.(E.values))
    cusp = dist <= 64eps(Float64)
    G = copy(req.gradients)
    if !cusp
        distance_grad = E.vectors * Diagonal(log.(E.values) ./ (dist .* E.values)) * E.vectors'
        G .+= (J' * spd_pack(distance_grad)) * penalties'
    end
    delta = Float64.(c.deltas)
    active = findall(>=(maximum(delta)-1e-6*max(1.,norm(delta,Inf))),delta)
    G = G[:,active]
    λ = penalties[active]
    N,blocks = _spd_normal_blocks(J,E)
    L = isempty(blocks) ? 0. : opnorm(N)^2
    w = fill(1/length(active),length(active))
    q = zeros(length(d))
    multipliers = zeros(size(N,2))
    r = G*w+(req.quadratic ? d/req.beta : zeros(length(d)))
    for k in 1:512
        _spd_remaining(req)
        _spd_count!(req,:spd_fit_iterations)
        oldnorm = norm(r)
        if L>0
            proposed = multipliers - (N'*r)/L
            for block in blocks
                proposed[block] = _spd_psd_projection(view(proposed,block))
            end
            r += N*(proposed-multipliers)
            multipliers = proposed
        end
        gq = cusp ? J*r : zero(q)
        j = argmin(G'*r - λ*norm(gq))
        extreme = iszero(norm(gq)) ? zero(q) : -λ[j]/norm(gq)*gq
        step = G[:,j]-G*w
        cusp && (step += J'*(extreme-q))
        den = dot(step,step)
        α = iszero(den) ? 0. : clamp(-dot(step,r)/den,0.,1.)
        w .*= 1-α
        w[j] += α
        q += α*(extreme-q)
        r += α*step
        oldnorm-norm(r) <= 2e-13*max(1.,oldnorm) && break
    end
    ω = zeros(req.p.m)
    ω[active] = w/sum(w)
    (;omega=ω,fit_residual=norm(r),fit_normal_count=size(N,2))
end

_spd_converged(code) = code in (:SUCCESS,:FTOL_REACHED,:XTOL_REACHED,:STOPVAL_REACHED)
function _spd_result_failure(codes)
    any(code->code in (:MAXTIME_REACHED,:seed_setup_time_limit),codes) && return :fail_inner_time
    :MAXEVAL_REACHED in codes && return :fail_inner_evaluations
    :fail_inner_local
end

function _spd_two_seeds(req,warm,native_solver)
    zero_seed = zeros(length(req.x))
    seeds = isnothing(warm) ? [zero_seed] : [zero_seed,_spd_restore(req,warm)]
    selected = nothing
    codes = Symbol[]
    for (j,seed) in enumerate(seeds)
        j==2 && _eu_call!(req.ledger,:spd_extra_seed_calls)
        seconds = _spd_remaining(req)/(length(seeds)-j+1)
        result = native_solver(req,seed,seconds)
        if isnothing(result)
            _spd_count!(req,:spd_seed_setup_time_limits)
            push!(codes,:seed_setup_time_limit)
            continue
        end
        _spd_count!(req,:spd_native_calls)
        push!(codes,result.code)
        _spd_count!(req,Symbol("spd_native_",result.code))
        _spd_remaining(req)
        _spd_count!(req,:spd_candidate_checks)
        e = _spd_evidence(req,result.direction)
        if isnothing(e)
            _spd_count!(req,:spd_feasibility_rejections)
            continue
        end
        candidate = (;e,code=result.code,seed=j)
        if isnothing(selected) || e.value < selected.e.value
            j==2 && _spd_count!(req,:spd_warm_wins)
            selected = candidate
        elseif e.value == selected.e.value
            _spd_count!(req,:spd_warm_ties)
            # The tied local value can support stopping if either seed converged.
            if _spd_converged(candidate.code) && !_spd_converged(selected.code)
                selected = candidate
            end
        end
    end
    _spd_remaining(req)
    isnothing(selected) && throw(ModelBudgetError(_spd_result_failure(codes),
        "no independently feasible SPD candidate; native codes $(codes)"))
    _spd_converged(selected.code) || throw(ModelBudgetError(_spd_result_failure((selected.code,)),
        "best feasible SPD candidate returned $(selected.code)"))
    e = selected.e
    e.value <= req.settings.ftol_abs+req.settings.constraint_tol || throw(
        ModelBudgetError(:fail_inner_local,"local SPD model exceeds its feasible zero value"))
    fit = _spd_fit(req,e)
    _spd_remaining(req)
    SPDLocalModel(merge(e,fit,(;status=:local_candidate,threshold_eligible=true,
        lower=e.value,upper=e.value,value_lower=e.value,gradients=BigFloat.(req.gradients),
        beta=req.beta,precision=53,native_code=selected.code,seed=selected.seed==1 ? :zero : :warm)))
end

"""Solve one local SPD model; the optional transported seed can be a timed thunk."""
function spd_model(p::SPDProblem,x,beta;quadratic=true,ledger=EuclideanLedger(),
        warm_start=nothing,assessment=false,gap_abs=1e-7,gap_rel=0.,max_precision=1024,
        xtol_rel=SPD_ORACLE_DEFAULTS.xtol_rel,xtol_abs=SPD_ORACLE_DEFAULTS.xtol_abs,
        ftol_abs=SPD_ORACLE_DEFAULTS.ftol_abs,constraint_tol=SPD_ORACLE_DEFAULTS.constraint_tol,
        maxeval=SPD_ORACLE_DEFAULTS.maxeval,initial_step=SPD_ORACLE_DEFAULTS.initial_step,
        native_solver=_spd_native_solve)
    all(t->isfinite(t) && t>0,(beta,xtol_rel,xtol_abs,ftol_abs,constraint_tol,initial_step)) &&
        maxeval>0 || throw(ArgumentError("invalid SPD model parameters"))
    settings = (;xtol_rel,xtol_abs,ftol_abs,constraint_tol,maxeval,initial_step)
    for key in _SPD_COUNTERS
        get!(ledger.counts,key,0)
    end
    _eu_call!(ledger,:model_solves)
    started = ledger.clock()
    try
        budget = (;ledger,deadline=started+ledger.inner_time_limit)
        _spd_remaining(budget)
        spd_feasible(p,x) || throw(ModelBudgetError(:fail_inner_local,"infeasible SPD base"))
        root = sqrt(Symmetric(spd_unpack(x)))
        _spd_count!(budget,:gradients,p.m)
        gradients = Float64.(spd_gradients(p,x))
        _spd_count!(budget,:support_evals,p.m)
        base_g = Float64.(first.(spd_bounds(p,x;smooth=false,support=true).support))
        req = (;budget...,p,x,beta=Float64(beta),quadratic,assessment,settings,root,gradients,base_g)
        _spd_two_seeds(req,warm_start,native_solver)
    finally
        ledger.times[:model_seconds] += ledger.clock()-started
    end
end
