const SPD_SQPGS_VERSION = "1.0.0"
const SPD_SQPGS_DEFAULTS = (stat_tol=1e-8,ineq_tol=1e-8,iter_max=1000,
    ftol_abs=1e-9,constraint_tol=1e-10,rounding_tol=1e-8,box_log_scale=4.)

function _spd_sqpgs_scale(req)
    hasproperty(req,:native_scale) && return req.native_scale
    magnitude=max(1.,maximum(norm,eachcol(req.gradients)),maximum(req.p.lambda))
    exp2(ceil(log2(magnitude)))
end

"""Prepare a local SPD epigraph without consuming a logical model invocation."""
function _spd_sqpgs_request(p,x,beta;ledger=EuclideanLedger(),quadratic=true,
        assessment=false,settings=SPD_SQPGS_DEFAULTS)
    isfinite(beta) && beta>0 || throw(ArgumentError("invalid model scale"))
    for key in (_SPD_COUNTERS...,:spd_rounding_moves,:spd_qp_solves,:spd_sampled_points)
        get!(ledger.counts,key,0)
    end
    for key in (:spd_largest_box_violation,:spd_largest_rounding_move)
        get!(ledger.times,key,0.)
    end
    req=(;p,x=spd_point(x),beta=Float64(beta),quadratic,assessment,ledger,settings,
        deadline=ledger.clock()+ledger.inner_time_limit)
    _spd_remaining(req)
    spd_feasible(p,x) || throw(ModelBudgetError(:fail_inner_local,"infeasible SPD base"))
    root=Matrix(sqrt(Symmetric(spd_unpack(x))))
    _spd_count!(req,:gradients,p.m)
    gradients=Float64.(spd_gradients(p,x))
    _spd_count!(req,:support_evals,p.m)
    base_g=Float64.(first.(spd_bounds(p,x;smooth=false,support=true).support))
    request=merge(req,(;root,gradients,base_g))
    merge(request,(;native_scale=_spd_sqpgs_scale(request)))
end

# The original Armijo search requests only values. A nonrepresentable trial
# has an infinite numerical penalty and is rejected; no gradient at that trial
# is needed. This is independent of the returned-endpoint correction rule.
function _spd_sqpgs_spectrum(req,d)
    E=eigen(Symmetric(spd_unpack(d)))
    F=req.root*E.vectors*Diagonal(exp.(E.values/2))
    all(isfinite,F) || throw(DomainError(d,"nonfinite SPD exponential factor"))
    S=svd(F)
    order=sortperm(S.S)
    sigma=S.S[order]
    all(>(0),sigma) || throw(DomainError(d,"singular numerical SPD exponential factor"))
    values=sigma.^2
    all(isfinite,values) || throw(DomainError(d,"nonfinite SPD exponential spectrum"))
    (;values,logs=2log.(sigma),vectors=S.U[:,order],right=S.V[:,order],
        frame=E.vectors,exponents=E.values)
end

function _spd_sqpgs_values(req,z)
    _spd_remaining(req)
    _spd_count!(req,:inner_iters)
    _spd_count!(req,:spd_constraint_evals)
    _spd_count!(req,:spd_model_component_evals,req.p.m)
    n=length(req.x)
    d=Float64.(view(z,1:n))
    scale=_spd_sqpgs_scale(req)
    f=z[end]+(req.quadratic ? dot(d,d)/(2req.beta*scale) : 0.)
    function reject()
        _spd_count!(req,:spd_trial_domain_rejections)
        (;f,c=fill(Inf,req.p.m+2))
    end
    all(isfinite,z) || return reject()
    try
        spectrum=_spd_sqpgs_spectrum(req,d)
        delta=req.gradients'*d+req.p.lambda*norm(spectrum.logs)-req.base_g
        b=req.settings.box_log_scale
        (;f,c=[delta./scale.-z[end];b*(log(SPD_BOX_LOWER)-first(spectrum.logs));
            b*(last(spectrum.logs)-log(SPD_BOX_UPPER))])
    catch err
        err isa Union{DomainError,OverflowError,LinearAlgebra.LAPACKException} || rethrow()
        reject()
    end
end

# Smooth epigraph objective and component inequalities. The distance at I has
# the valid zero subgradient; an extremal eigenvector selects a valid box
# subgradient at repeated eigenvalues. Gradient sampling handles these cusps.
function _spd_sqpgs_terms(req,z)
    _spd_remaining(req)
    _spd_count!(req,:inner_iters)
    _spd_count!(req,:spd_constraint_evals)
    _spd_count!(req,:spd_model_component_evals,req.p.m)
    n=length(req.x)
    d=Float64.(view(z,1:n))
    scale=_spd_sqpgs_scale(req)
    E=_spd_sqpgs_spectrum(req,d)
    distance=norm(E.logs)
    # If F=B*U*diag(exp(s/2))=Q*diag(sigma)*V', the pullback of a
    # spectral derivative has no 1/lambda factors. This avoids squaring F's
    # condition number merely to recover the small positive eigenvalues.
    divided=map(Iterators.product(E.exponents,E.exponents)) do (a,b)
        t=(a-b)/2
        iszero(t) ? 1. : sinh(t)/t
    end
    pullback(w)=spd_pack(E.frame*(divided.*(E.right*Diagonal(w)*E.right'))*E.frame')
    distance_gradient=distance<=64eps(Float64) ? zeros(n) : pullback(E.logs/distance)
    delta=req.gradients'*d+req.p.lambda*distance-req.base_g
    b=req.settings.box_log_scale
    c=[delta./scale.-z[end];b*(log(SPD_BOX_LOWER)-first(E.logs));
        b*(last(E.logs)-log(SPD_BOX_UPPER))]
    J=zeros(req.p.m+2,n+1)
    J[1:req.p.m,1:n].=(req.gradients'+req.p.lambda*distance_gradient')./scale
    J[1:req.p.m,end].=-1.
    lower=zeros(req.p.n);lower[1]=b
    upper=zeros(req.p.n);upper[end]=b
    J[end-1,1:n].=-pullback(lower)
    J[end,1:n].=pullback(upper)
    f=z[end]+(req.quadratic ? dot(d,d)/(2req.beta*scale) : 0.)
    g=[req.quadratic ? d/(req.beta*scale) : zeros(n);1.]
    (;f,g,c,J)
end

# Identity depends on the represented problem and seed, never on process hash,
# wall clock, run ordering, or how many earlier observations were resumed.
function _spd_sqpgs_seed(req,seed)
    bytes=IOBuffer()
    for a in (Float64.(req.x),vec(req.gradients),req.base_g,req.p.lambda,Float64.(seed))
        for v in a
            write(bytes,htol(reinterpret(UInt64,Float64(v))))
        end
    end
    write(bytes,htol(reinterpret(UInt64,req.beta)),UInt8(req.quadratic))
    digest=sha256(take!(bytes))
    value=foldl((s,b)->(s<<8)|UInt64(b),digest[1:4];init=UInt64(0))
    Int(mod(value,2147483646))+1
end

function _spd_sqpgs_native_solve(req,seed,seconds;observer=nothing,random_seed=nothing,qp_observer=nothing)
    started=req.ledger.clock()
    scale=_spd_sqpgs_scale(req)
    t=all(iszero,seed) ? 0. : maximum(_spd_native_terms(req,seed).delta)/scale
    rng_seed=isnothing(random_seed) ? _spd_sqpgs_seed(req,seed) : random_seed
    remaining=min(_spd_remaining(req),seconds-(req.ledger.clock()-started))
    remaining>0 || return nothing
    function observe(event)
        if event.event==:finished
            _spd_count!(req,:spd_qp_solves,event.qp_solves)
            _spd_count!(req,:spd_sampled_points,event.sampled_points)
        end
        isnothing(observer) || observer(event)
    end
    result=try
        sqpgs_solve(z->_spd_sqpgs_terms(req,z),[Float64.(seed);t];
            pO=0,pI=fill(2(length(seed)+1),req.p.m+2),
            stat_tol=req.settings.stat_tol,ineq_tol=req.settings.ineq_tol,
            iter_max=req.settings.iter_max,
            seconds=remaining,clock=req.ledger.clock,
            seed=rng_seed,observer=observe,value_callback=z->_spd_sqpgs_values(req,z),qp_observer)
    catch err
        err isa Union{DomainError,OverflowError,LinearAlgebra.LAPACKException} || rethrow()
        return (;direction=nothing,epigraph=nothing,code=:QP_ERROR,solver_result=nothing,
            random_seed=rng_seed,exception=sprint(showerror,err))
    end
    (;direction=result.x[1:end-1],epigraph=result.x[end]*scale,code=result.code,
        solver_result=result,random_seed=rng_seed)
end

"""Check a returned endpoint, correcting only box violations at most 1e-8."""
function _spd_sqpgs_evidence(req,v)
    v isa AbstractVector || return nothing
    d=Float64.(v)
    length(d)==length(req.x) && all(isfinite,d) || return nothing
    try
        y=spd_step(req.x,d,1.)
        Y=spd_unpack(y)
        E=_spd_eigen(Symmetric(Y))
        violation=_spd_violation(E.values)
        req.ledger.times[:spd_largest_box_violation]=max(
            req.ledger.times[:spd_largest_box_violation],violation)
        violation<=req.settings.rounding_tol || return nothing
        move=0.
        if violation>0
            clipped=Matrix(_spd_eigenmatrix(E,clamp.(E.values,SPD_BOX_LOWER,SPD_BOX_UPPER)))
            move=norm(clipped-Y)
            d=Float64.(spd_log(req.x,spd_point(clipped)))
            y=spd_step(req.x,d,1.)
            _spd_count!(req,:spd_rounding_moves)
            req.ledger.times[:spd_largest_rounding_move]=max(
                req.ledger.times[:spd_largest_rounding_move],move)
        end
        # The re-exponentiation can differ from the clipped matrix by a few
        # ulps. The existing outer numerical geometry check still applies.
        spd_feasible(req.p,y) || return nothing
        _spd_count!(req,:support_evals,req.p.m)
        g=Float64.(first.(spd_bounds(req.p,y;smooth=false,support=true).support))
        slopes=req.gradients'*d
        gd=g-req.base_g
        delta=slopes+gd
        value=maximum(delta)+(req.quadratic ? dot(d,d)/(2req.beta) : 0.)
        isfinite(value) || return nothing
        (;direction=BigFloat.(d),value=BigFloat(value),deltas=BigFloat.(delta),
            smooth_slopes=_spd_value_pair.(slopes),g_deltas=_spd_value_pair.(gd),
            delta_bounds=_spd_value_pair.(delta),base_g_bounds=_spd_value_pair.(req.base_g),
            endpoint_g_bounds=_spd_value_pair.(g),endpoint_support=BigFloat.(g),endpoint=y,
            original_box_violation=violation,rounding_move=move)
    catch err
        err isa Union{DomainError,ArgumentError,OverflowError,LinearAlgebra.LAPACKException} || rethrow()
        nothing
    end
end

_spd_sqpgs_failure(codes)=any(==(:MAXTIME_REACHED),codes) ? :fail_inner_time :
    any(==(:MAXITER_REACHED),codes) ? :fail_inner_evaluations : :fail_inner_local

function _spd_sqpgs_two_seeds(req,warm,native_solver)
    seeds=isnothing(warm) ? [zeros(length(req.x))] :
        [zeros(length(req.x)),_spd_restore(req,warm)]
    selected=nothing
    codes=Symbol[]
    for (j,seed) in enumerate(seeds)
        j==2 && _eu_call!(req.ledger,:spd_extra_seed_calls)
        result=native_solver(req,seed,_spd_remaining(req)/(length(seeds)-j+1))
        if isnothing(result)
            _spd_count!(req,:spd_seed_setup_time_limits)
            push!(codes,:MAXTIME_REACHED)
            continue
        end
        _spd_count!(req,:spd_native_calls)
        push!(codes,result.code)
        _spd_count!(req,Symbol("spd_native_",result.code))
        _spd_remaining(req)
        _spd_count!(req,:spd_candidate_checks)
        e=_spd_sqpgs_evidence(req,result.direction)
        if isnothing(e)
            _spd_count!(req,:spd_feasibility_rejections)
            continue
        end
        candidate=(;e,code=result.code,seed=j)
        if isnothing(selected) || e.value<selected.e.value
            j==2 && _spd_count!(req,:spd_warm_wins)
            selected=candidate
        elseif e.value==selected.e.value
            _spd_count!(req,:spd_warm_ties)
            result.code==:SUCCESS && selected.code!=:SUCCESS && (selected=candidate)
        end
    end
    _spd_remaining(req)
    isnothing(selected) && throw(ModelBudgetError(_spd_sqpgs_failure(codes),
        "no independently feasible SQP-GS endpoint; native codes $codes"))
    selected.code==:SUCCESS || throw(ModelBudgetError(_spd_sqpgs_failure((selected.code,)),
        "best feasible SQP-GS endpoint returned $(selected.code)"))
    e=selected.e
    e.value<=req.settings.ftol_abs+req.settings.constraint_tol || throw(
        ModelBudgetError(:fail_inner_local,"local SPD model exceeds its feasible zero value"))
    fit=_spd_fit(req,e)
    _spd_remaining(req)
    SPDLocalModel(merge(e,fit,(;status=:local_candidate,threshold_eligible=true,
        lower=e.value,upper=e.value,value_lower=e.value,gradients=BigFloat.(req.gradients),
        beta=req.beta,precision=53,native_code=selected.code,seed=selected.seed==1 ? :zero : :warm)))
end

"""SQP-GS candidate generator with the unchanged local-model and seed policy."""
function spd_sqpgs_model(p::SPDProblem,x,beta;quadratic=true,ledger=EuclideanLedger(),
        warm_start=nothing,assessment=false,gap_abs=1e-7,gap_rel=0.,max_precision=1024,
        native_solver=_spd_sqpgs_native_solve)
    _eu_call!(ledger,:model_solves)
    started=ledger.clock()
    try
        req=_spd_sqpgs_request(p,x,beta;ledger,quadratic,assessment)
        # Include request preparation in the cumulative model budget.
        req=merge(req,(;deadline=started+ledger.inner_time_limit))
        _spd_sqpgs_two_seeds(req,warm_start,native_solver)
    finally
        ledger.times[:model_seconds]+=ledger.clock()-started
    end
end
