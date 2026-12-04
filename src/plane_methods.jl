const PLANE_METHOD_VERSION = "1.0.0"
const PLANE_METHOD_DEFAULTS = EUCLIDEAN_METHOD_DEFAULTS

"""Eligible method settings in their reporting order."""
function plane_settings(pattern::AbstractString)
    settings = euclidean_settings()[1:14]
    pattern == "HH" && return filter(s->s.method==:core && s.beta_rule==:fixed,settings)
    pattern in PLANE_PATTERNS || throw(ArgumentError("unknown plane pattern $pattern"))
    if occursin('B',pattern)
        append!(settings,[(id="cg_armijo",method=:cg_armijo,control=:N0,beta_rule=:fixed),
            (id="cg_nonmonotone",method=:cg_nonmonotone,control=:average,beta_rule=:fixed)])
    elseif pattern == "DC"
        push!(settings,(id="bento_subgradient",method=:bento_subgradient,
            control=:none,beta_rule=:fixed))
    end
    settings
end
plane_settings(p::PlaneProblem) = plane_settings(p.pattern)

_outer_initial_point(::PlaneProblem,x) = plane_point(x)
_outer_step(::PlaneProblem,x,d,t) = plane_step(x,d,t)
_outer_components(p::PlaneProblem) = length(p.kappa)
_outer_accepted_precision(::PlaneProblem,base,trial) = trial

# A full exp endpoint can differ from its spatial rounding even at t=1.
# Preserve its base and direction for exact N1 replay, with no path ancestry.
_outer_n1_endpoint(::PlaneProblem,x,d,t) = plane_step(x,d,1)

function _plane_verified_point(p,x,bits,max_precision)
    plane_feasible(p,x;bits) && return true
    any(b->bits < b <= max_precision && plane_feasible(p,x;bits=b),(128,256,512,1024))
end

function _outer_accepted_point(p::PlaneProblem,trial,bits,max_precision)
    x = plane_endpoint(trial)
    _plane_verified_point(p,x,bits,max_precision) || throw(ModelBudgetError(:fail_inner_certificate,
        "rounded accepted coordinates failed the original domain check"))
    x
end

function _outer_spectral_pair(p::PlaneProblem,old_x,x,cert,counts)
    n = _outer_components(p)
    _euclidean_count!(counts,:outer_grad_evals,n)
    _euclidean_count!(counts,:grad_evals_accepted,n)
    new_gradients = plane_gradients(p,x)
    _euclidean_count!(counts,:log_calls)
    _euclidean_count!(counts,:parallel_transport_calls)
    plane_spectral_pair(p,old_x,x,cert.gradients,new_gradients,cert.omega)
end

_plane_ambiguous_indicator(err) = err isa DomainError && err.msg == "indicator feasibility unresolved"

# Fixed-point support evaluations can straddle an indicator boundary at one
# precision after a smooth-only decision succeeds. Retry the same point, with
# all evaluations charged and all attempts subject to the run deadline.
function _plane_resolve_values(evaluate,ledger,bits,max_precision)
    levels = (128,256,512,1024)
    while true
        euclidean_checkpoint!(ledger)
        value = try
            setprecision(BigFloat,max(128,bits)) do
                evaluate(bits)
            end
        catch err
            ambiguous = _plane_ambiguous_indicator(err) ||
                (err isa ModelBudgetError && err.status == :unresolved_decision)
            ambiguous || rethrow()
            euclidean_checkpoint!(ledger)
            next = findfirst(b -> bits < b <= max_precision,levels)
            isnothing(next) && throw(ModelBudgetError(:unresolved_decision,
                "indicator feasibility unresolved at the precision cap"))
            bits = levels[next]
            continue
        end
        euclidean_checkpoint!(ledger)
        return value
    end
end

function _outer_values(p::PlaneProblem,x,ledger,bits,max_precision;kwargs...)
    _plane_resolve_values(ledger,bits,max_precision) do b
        _euclidean_eval(p,x,ledger.counts,b;kwargs...)
    end
end

function _outer_liu_scale(p::PlaneProblem,x,ledger,bits,max_precision)
    counts = ledger.counts
    cost = p.loss==:squared ? _outer_components(p) : 0
    _plane_resolve_values(ledger,bits,max_precision) do b
        _euclidean_count!(counts,:liu_f_evals,cost)
        _euclidean_count!(counts,:liu_g_evals,cost)
        _euclidean_count!(counts,:f_evals,cost)
        _euclidean_count!(counts,:outer_support_evals,cost)
        plane_liu_info(p,x;bits=b).l
    end
end

function _euclidean_eval(p::PlaneProblem,x,counts,bits;smooth=false,support=false,component=nothing)
    n = isnothing(component) ? _outer_components(p) : 1
    smooth && _euclidean_count!(counts,:f_evals,n)
    support && _euclidean_count!(counts,:outer_support_evals,n)
    v = try
        plane_bounds(p,x;bits,component,smooth,support)
    catch err
        if _plane_ambiguous_indicator(err)
            throw(ModelBudgetError(:unresolved_decision,err.msg))
        end
        rethrow()
    end
    (;f=_euclidean_intervals(v.smooth),g=_euclidean_intervals(v.support))
end

"""Run a hyperbolic-plane method from stored spatial coordinates."""
function solve_plane(p::PlaneProblem,x0;setting="explicit_n0_fixed",track=false,callback=nothing,
        selection=:negative,retain_path=false,model=plane_model,refine=plane_refine!,
        direction_bounds=plane_direction_bounds,clock=_euclidean_clock,kwargs...)
    cfg = _outer_options(PLANE_METHOD_DEFAULTS,(;kwargs...),"hyperbolic-plane")
    id = setting isa NamedTuple ? setting.id : String(setting)
    settings = plane_settings(p)
    idx = findfirst(s->s.id==id,settings)
    isnothing(idx) && throw(ArgumentError("setting $id is ineligible for pattern $(p.pattern)"))
    s = settings[idx]
    selection in (:negative,:positive) || throw(ArgumentError("unknown selection $selection"))
    selection==:positive && !p.diagnostic && throw(ArgumentError(
        "the positive selection requires the symmetric two-minimizer example"))
    p.diagnostic && !all(iszero,x0) && throw(ArgumentError(
        "the symmetric two-minimizer example starts at the exact origin"))
    bits = min(256,cfg.max_precision)
    length(x0)==2 && all(isfinite,x0) && _plane_verified_point(p,x0,bits,cfg.max_precision) ||
        throw(ArgumentError("the initial point must be a feasible hyperbolic-plane point"))
    setprecision(BigFloat,max(128,bits)) do
        if s.method == :bento_subgradient
            return _plane_bento_run(p,x0,s,cfg,model,clock,track,callback,retain_path)
        end
        # The explicit choice belongs to the symmetric two-minimizer example at its
        # origin. Ordinary runs and subsequent iterates use the common oracle.
        selected_model(p,x,b;kw...) = model(p,x,b;
            selection=p.diagnostic && all(iszero,x) ? selection : :negative,kw...)
        _euclidean_run(p,x0,s,cfg,selected_model,refine,direction_bounds,clock,track,
            callback,bits;retain_path)
    end
end

function _plane_bento_direction(component_subgradients)
    aggregate = vec(sum(component_subgradients;dims=2))
    all(iszero,aggregate) && return aggregate
    maxnorm = maximum(norm,eachcol(component_subgradients))
    -aggregate/(size(component_subgradients,2)*maxnorm)
end

function _plane_bento_run(p,x0,s,cfg,model,clock,track,callback,retain_path)
    started = clock()
    ledger = EuclideanLedger(;cfg.time_limit,cfg.inner_time_limit,cfg.maxcalls,clock)
    counts = _outer_counts!(ledger)
    k = 0
    x = plane_point(x0)
    path = retain_path ? [copy(x)] : nothing
    history = IterRecord[]
    evidence = nothing
    assess_time = 0.
    function assess!()
        euclidean_checkpoint!(ledger)
        counts[:model_calls] < cfg.maxcalls ||
            throw(ModelBudgetError(:fail_maxsolves,"model solve cap reached"))
        _euclidean_count!(counts,:assessment_models)
        g0 = counts[:support_evals]
        grad0 = counts[:gradients]
        tic = clock()
        try
            cert = model(p,x,1.;quadratic=true,ledger,gap_abs=cfg.gap_abs,
                gap_rel=0.,max_precision=cfg.max_precision)
            euclidean_checkpoint!(ledger)
            cert.status == :certified || throw(ModelBudgetError(cert.status,
                "uncertified beta-one assessment"))
            evidence = (;lower=_negate_bound(cert.upper),upper=_negate_bound(cert.lower))
        finally
            assess_time += max(0.,clock()-tic)
            _euclidean_count!(counts,:assessment_support_evals,counts[:support_evals]-g0)
            _euclidean_count!(counts,:assessment_grad_evals,counts[:gradients]-grad0)
        end
        nothing
    end
    function finish(flag,reason=String(flag))
        inclusive = max(0.,clock()-started)
        times = _outer_totals!(ledger,inclusive,0.,assess_time,0.)
        primary = times[:primary]
        available = !isnothing(evidence)
        current_reason = available ? nothing : "no current-point certificate: $reason"
        metrics = Dict{Symbol,Any}(:method=>s.method,:setting=>s.id,:reason=>reason,
            :counters=>copy(counts),:times=>times,:caps=>cfg,:primary_seconds=>primary,
            :inclusive_seconds=>inclusive,:time_model=>0.,:time_assess=>assess_time,
            :final_crit_lower=>available ? evidence.lower : nothing,
            :final_crit_upper=>available ? evidence.upper : nothing,
            :final_crit_beta=>available ? 1. : nothing,
            :final_crit_source=>available ? :assessment_beta_one : :unavailable,
            :current_interval_reason=>current_reason,:final_crit_reason=>current_reason,
            :final_vnorm=>nothing,:last_native_vnorm=>nothing,:last_native_iterate=>nothing,
            :final_f=>nothing,:final_f_reason=>"subgradient method uses no objective values",
            :liu_l=>nothing,:theory_scope=>p.loss==:cauchy ?
                "heuristic on negative curvature with nonconvex smooth loss" :
                "heuristic on negative curvature")
        isnothing(path) || (metrics[:paths] = path)
        if flag == :success && track
            push!(history,IterRecord(k,counts[:f_evals],inclusive,
                Dict{Symbol,Any}(:terminal=>true,:criticality=>evidence.upper)))
        end
        make_result(;converged=flag==:success,iterations=k,f_evals=counts[:f_evals],
            cpu_time=primary,x,flag,history,metrics)
    end
    success() = !isnothing(evidence) &&
        _exact_rational(evidence.upper)<=_exact_rational(cfg.tolerance)
    try
        while true
            euclidean_checkpoint!(ledger)
            k % 10 == 0 && assess!()
            success() && return finish(:success)
            k == cfg.maxiter && return finish(:fail_maxit)
            counts[:model_calls] >= cfg.maxcalls && return finish(:fail_maxsolves)
            n = _outer_components(p)
            _euclidean_count!(counts,:outer_grad_evals,n)
            _euclidean_count!(counts,:subgradient_evals,n)
            v = _plane_bento_direction(plane_subgradients(p,x))
            euclidean_checkpoint!(ledger)
            if all(iszero,v)
                # Finite-precision cancellation alone proves no criticality
                # bound. Reuse the current assessment or obtain one now.
                isnothing(evidence) && assess!()
                return success() ? finish(:success) : finish(:fail_inner_certificate,
                    "zero computed aggregate without a stationary common certificate")
            end
            alpha = 1//(k+1)
            next = _outer_accepted_point(p,plane_step(x,v,alpha),min(256,cfg.max_precision),
                cfg.max_precision)
            euclidean_checkpoint!(ledger)
            crit = isnothing(evidence) ? NaN : Float64(evidence.upper)
            x = next
            k += 1
            evidence = nothing
            _euclidean_count!(counts,:accepted_trials)
            _euclidean_count!(counts,:grad_evals_accepted,n)
            isnothing(path) || push!(path,copy(x))
            track && push!(history,IterRecord(k-1,counts[:f_evals],clock()-started,
                Dict{Symbol,Any}(:alpha=>alpha)))
            isnothing(callback) || callback(k-1,crit,cfg.maxiter)
        end
    catch err
        err isa InterruptException && rethrow()
        err isa ModelBudgetError && return finish(err.status,err.reason)
        finish(:numerical_error,sprint(showerror,err))
    end
end
