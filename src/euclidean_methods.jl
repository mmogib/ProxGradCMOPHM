const EUCLIDEAN_METHOD_VERSION = "1.0.0"
const EUCLIDEAN_METHOD_DEFAULTS = (time_limit=120., inner_time_limit=30., maxiter=2000,
    maxcalls=10000, max_reductions=60, gap_abs=1e-7, gap_rel=.01, tolerance=1e-6,
    max_precision=1024)

"""Published and ablation settings in the Euclidean benchmark."""
function euclidean_settings()
    settings = [(id=s["id"], method=Symbol(s["method"]), control=Symbol(s["control"]),
        beta_rule=Symbol(s["beta_rule"])) for s in experiment_settings()]
    for (method,control) in ((:cg_armijo,:N0), (:cg_nonmonotone,:average),
            (:tanabe_armijo,:N0), (:bello_explicit,:N0), (:chen_average,:average),
            (:peng_max,:window), (:peng_average,:average), (:zhao_gumo,:gumo))
        push!(settings, (;id=String(method), method, control, beta_rule=:fixed))
    end
    settings
end

function _euclidean_setting(setting)
    id = setting isa NamedTuple ? setting.id : String(setting)
    settings = euclidean_settings()
    i = findfirst(s->s.id==id, settings)
    isnothing(i) && throw(ArgumentError("unknown Euclidean setting $id"))
    settings[i]
end

_euclidean_clock() = time_ns() / 1e9
_euclidean_count!(counts, name, n=1) = (counts[name] = get(counts,name,0) + n)
_euclidean_interval(bounds) = IA.interval(BigFloat, bounds...)
_euclidean_intervals(bounds) = _euclidean_interval.(bounds)
_euclidean_midpoints(a) = [Float64(IA.mid(v)) for v in a]

function _euclidean_step(x, d, alpha)
    t = _exact_rational(alpha)
    [_dyadic_float(_exact_rational(x[i]) + t * _exact_rational(d[i])) for i in eachindex(x)]
end

# These defaults also serve the lightweight Euclidean method fixtures.
_outer_step(problem,x,d,t) = _euclidean_step(x,d,t)
_outer_accepted_point(problem,trial,bits,max_precision) = trial
_outer_n1_endpoint(problem,x,d,t) = t == 1 ? nothing : _outer_step(problem,x,d,1.)
_outer_components(problem) = size(problem.weights,2)
_outer_initial_point(problem,x) = [_dyadic_float(_exact_rational(v)) for v in x]
_outer_liu_scale(problem,x,ledger,bits,max_precision) = _parameter_float_up(
    _exact_rational(max(1,euclidean_lipschitz(problem)))*(101//100))
_outer_accepted_precision(problem,base,trial) = base
_outer_values(problem,x,ledger,bits,max_precision;kwargs...) =
    _euclidean_eval(problem,x,ledger.counts,bits;kwargs...)
_outer_local_model(problem) = false
_outer_call_model(model,problem,x,b,assessment;kwargs...) = model(problem,x,b;kwargs...)
function _outer_check_model(problem,model)
    model.status == :certified || throw(ModelBudgetError(model.status,"uncertified model"))
end

function _outer_stopping_metrics(problem,evidence,reason)
    available = !isnothing(evidence)
    current_reason = available ? nothing : "no current-point certificate: $reason"
    Dict{Symbol,Any}(:final_crit_lower=>available ? evidence.lower : nothing,
        :final_crit_upper=>available ? evidence.upper : nothing,
        :final_crit_source=>available ? evidence.source : :unavailable,
        :current_interval_reason=>current_reason,:final_crit_reason=>current_reason,
        :final_crit_beta=>available ? evidence.beta : nothing)
end

function _outer_spectral_pair(problem,old_x,x,cert,counts)
    n = count(>(0),problem.weights)
    _euclidean_count!(counts,:outer_grad_evals,n)
    _euclidean_count!(counts,:grad_evals_accepted,n)
    next_grad = euclidean_gradients(problem,x)
    displacement = x-old_x
    y = (next_grad-cert.gradients)*BigFloat.(cert.omega)
    dot(displacement,displacement),dot(displacement,y)
end

function _euclidean_decision(margins)
    all(v -> IA.inf(v) >= 0, margins) && return :accepted
    any(v -> IA.sup(v) < 0, margins) && return :rejected
    throw(ModelBudgetError(:unresolved_decision, "trial acceptance intervals overlap zero"))
end

function _euclidean_interpolate(t, value0, value_t, slope)
    # Bello-Cruz et al., p. 457. The interpolant proposes a trial only.
    deriv = IA.mid(slope)
    den = 2 * (IA.mid(value_t) - IA.mid(value0) - t*deriv)
    q = deriv < 0 && den > 0 ? Float64(-deriv*t^2/den) : NaN
    .1t <= q <= .9t ? q : .5t
end

# Each counter here denotes newly evaluated scalar output components. A model
# endpoint already computed by the oracle is available at every unit trial.
function _euclidean_eval(problem,point,counts,bits; smooth=false,support=false,component=nothing)
    cols = isnothing(component) ? axes(problem.weights,2) : component:component
    # A weighted scalarization may need multiple original objectives. Its
    # shared support values are evaluated once for the selected columns.
    if smooth
        n = sum(count(>(0),view(problem.weights,:,k)) for k in cols)
        _euclidean_count!(counts,:f_evals,n)
    end
    if support
        n = count(i->any(k->problem.weights[i,k]>0,cols),axes(problem.weights,1))
        _euclidean_count!(counts,:outer_support_evals,n)
    end
    v = euclidean_bounds(problem,point; bits,component,smooth,support)
    (;f=_euclidean_intervals(v.smooth), g=_euclidean_intervals(v.support))
end

# Coordinates suffice to reconstruct a reference at a finer precision. N1
# additionally uses the full model endpoint when its accepted step is damped.
# No QP witnesses or rejected trial points enter this history.
mutable struct _EuclideanReferenceHistory
    points::Vector{Vector{BigFloat}}
    first_iteration::Int
    n1_steps::Vector{Tuple{Float64,Union{Nothing,AbstractVector{BigFloat}}}}
    cached::Dict{Int,NamedTuple}
end
_EuclideanReferenceHistory(x) = _EuclideanReferenceHistory([x],0,
    Tuple{Float64,Union{Nothing,AbstractVector{BigFloat}}}[],Dict{Int,NamedTuple}())

function _euclidean_remember_step!(history,control,x,t,endpoint)
    push!(history.points,x)
    if control == :N1
        push!(history.n1_steps,(t,endpoint))
    elseif control in (:N0,:N2,:window)
        keep = control == :N0 ? 1 : 5
        if length(history.points) > keep
            popfirst!(history.points)
            history.first_iteration += 1
        end
    end
end

function _euclidean_initial_reference(f,g)
    F = f+g
    (;f,g,F,nu=zero.(F),reference=F,weight=IA.interval(BigFloat,1),window=[F])
end

function _euclidean_replay_reference(problem,h,s,k,bits,ledger;max_precision=bits)
    cached = get(h.cached,bits,nothing)
    if !isnothing(cached) && cached.k == k
        return cached.state
    end
    function values(i; smooth=true,support=true)
        euclidean_checkpoint!(ledger)
        v = _outer_values(problem,h.points[i],ledger,bits,max_precision;smooth,support)
        euclidean_checkpoint!(ledger)
        v
    end
    setprecision(BigFloat,max(128,bits)) do
        if isnothing(cached) || cached.k < h.first_iteration
            v = values(1)
            state = _euclidean_initial_reference(v.f,v.g)
            from = h.first_iteration
        else
            state = cached.state
            from = cached.k
        end
        for iteration in from+1:k
            i = iteration-h.first_iteration+1
            v = values(i)
            t = 1.
            gd = nothing
            if s.control == :N1
                t,endpoint = h.n1_steps[iteration]
                g = if isnothing(endpoint)
                    v.g
                else
                    euclidean_checkpoint!(ledger)
                    _outer_values(problem,endpoint,ledger,bits,max_precision;support=true).g
                end
                gd = g - state.g
            end
            state = _euclidean_reference(state,s,v.f,v.g,t,gd)
            euclidean_checkpoint!(ledger)
        end
        h.cached[bits] = (;k,state)
        state
    end
end

function _euclidean_trial(problem,x,cert,state,s,t,bello_stage,counts,bits)
    m = _outer_components(problem)
    method = s.method
    point = _outer_step(problem,x,cert.direction,t)
    g_delta = _euclidean_intervals(cert.g_deltas)
    components = _euclidean_intervals(cert.delta_bounds)
    candidate = _euclidean_interval((cert.value_lower,cert.upper))
    slope = _interval_max(components)
    C(v) = IA.interval(BigFloat,v)

    function smooth_values(selected=nothing)
        _euclidean_eval(problem,point,counts,bits; smooth=true,component=selected).f
    end
    function support_values()
        t == 1 && return _euclidean_intervals(cert.endpoint_g_bounds)
        _euclidean_eval(problem,point,counts,bits; support=true).g
    end

    method == :lipschitz && return (;accepted=true,point,f=nothing,
        g=_euclidean_intervals(cert.endpoint_g_bounds),tr_state=nothing)

    # Bello-Cruz: test one smooth component, then full monotonicity. After a
    # monotonicity rejection, all subsequent trials use only smooth components.
    if method == :bello_explicit
        smooth_slope = hasproperty(cert,:smooth_slopes) ?
            _euclidean_intervals(cert.smooth_slopes) : components .- g_delta
        quad = C(1.9999)/2 * sum(abs2,C.(cert.direction))
        limit = state.f + C(t) * (smooth_slope .+ quad)
        if bello_stage == :leading
            j = argmax(IA.mid.(smooth_slope))
            all(i->i==j || IA.inf(smooth_slope[j])>=IA.sup(smooth_slope[i]),1:m) ||
                throw(ModelBudgetError(:unresolved_decision,"leading smooth slope is ambiguous"))
            fj = only(smooth_values(j))
            if _euclidean_decision([limit[j]-fj]) == :rejected
                next_t = _euclidean_interpolate(t,state.f[j],fj,smooth_slope[j])
                return (;accepted=false,next_t,stage=:leading)
            end
            f = [i == j ? fj : only(smooth_values(i)) for i in 1:m]
            g = support_values()
            margins = state.F - (f + g)
            if _euclidean_decision(margins) == :accepted
                return (;accepted=true,point,f,g,tr_state=nothing)
            end
        else
            f = smooth_values()
            margins = limit - f
            if _euclidean_decision(margins) == :accepted
                return (;accepted=true,point,f,g=nothing,tr_state=nothing)
            end
        end
        i = findfirst(v -> IA.sup(v) < 0,margins)
        next_t = _euclidean_interpolate(t,state.f[i],f[i],smooth_slope[i])
        return (;accepted=false,next_t,stage=:all_smooth)
    end

    f = smooth_values()
    g = nothing
    tr_state = nothing
    if method in (:core,:parameter) || (method == :full_objective && t == 1)
        margins = state.f + state.nu - f + C(t)*(C(1e-4)*candidate .- g_delta)
    elseif method == :regularization
        # g(endpoint)-g(base) is already enclosed at this full trial.
        ratio = _interval_min(state.f - f - g_delta) / (-candidate)
        tr_state = _tr_ratio_decision(ratio)
        tr_state == :unresolved &&
            throw(ModelBudgetError(:unresolved_decision,"regularization ratio straddles a threshold"))
        return tr_state == :rejected ? (;accepted=false,next_t=.5t,stage=bello_stage) :
            (;accepted=true,point,f,g,tr_state)
    else
        g = support_values()
        # All the published full-objective Armijo rules use the first-order
        # component maximum, without the proximal quadratic (Li uses an LP).
        predicted = method == :full_objective ? candidate : slope
        armijo = method in (:cg_armijo,:cg_nonmonotone) ? .1 : 1e-4
        margins = state.reference - (f + g) .+ C(armijo)*C(t)*predicted
    end
    _euclidean_decision(margins) == :accepted && return (;accepted=true,point,f,g,tr_state)
    if method in (:peng_max,:peng_average)
        # Peng et al. specify coordinatewise quadratic interpolation. Select
        # the first violated coordinate and use its composite model slope.
        i = findfirst(v -> IA.sup(v) < 0,margins)
        next_t = _euclidean_interpolate(t,state.F[i],f[i]+g[i],components[i])
    else
        next_t = .5t
    end
    (;accepted=false,next_t,stage=bello_stage)
end

"""Run one Euclidean method, using beta-one criticality for every stopping test."""
function solve_euclidean(problem,x0; setting="explicit_n0_fixed",track=false,callback=nothing,
        model=euclidean_model,refine=euclidean_refine!,direction_bounds=euclidean_direction_bounds,
        clock=_euclidean_clock,kwargs...)
    cfg = _outer_options(EUCLIDEAN_METHOD_DEFAULTS,(;kwargs...),"Euclidean")
    s = _euclidean_setting(setting)
    length(x0) == length(problem.lower) && all(problem.lower .<= x0 .<= problem.upper) ||
        throw(ArgumentError("the initial point must belong to the box"))
    bits = min(256,cfg.max_precision)
    setprecision(BigFloat,max(128,bits)) do
        _euclidean_run(problem,x0,s,cfg,model,refine,direction_bounds,clock,track,callback,bits)
    end
end

function _outer_options(defaults,settings,label)
    unknown = setdiff(keys(settings),keys(defaults))
    isempty(unknown) || throw(ArgumentError("unknown $label options: $unknown"))
    cfg = merge(defaults,settings)
    cfg.maxiter >= 0 && cfg.maxcalls >= 1 && cfg.max_reductions >= 0 &&
        cfg.time_limit > 0 && cfg.inner_time_limit > 0 && cfg.gap_abs > 0 &&
        cfg.gap_rel > 0 && cfg.tolerance > 0 &&
        cfg.max_precision in (53,128,256,512,1024) ||
        throw(ArgumentError("invalid $label method options"))
    cfg
end

function _outer_counts!(ledger)
    counts = ledger.counts
    for key in (:native_models,:assessment_models,:rejected_models,:assessment_skips,
            :assessment_reuses,:assessment_support_evals,:assessment_grad_evals,
            :accepted_trials,:rejected_trials,:f_evals,:outer_support_evals,
            :outer_grad_evals,:f_evals_accepted,:f_evals_rejected,:g_evals_accepted,
            :g_evals_rejected,:grad_evals_accepted,:grad_evals_rejected,
            :rejected_model_g_evals,:rejected_model_grad_evals,:reference_f_evals,:reference_g_evals,
            :accepted_model_g_evals,:accepted_model_grad_evals)
        counts[key] = 0
    end
    counts
end

function _outer_totals!(ledger,inclusive,native_time,assess_time,replay_time)
    counts = ledger.counts
    counts[:g_evals] = get(counts,:support_evals,0) + counts[:outer_support_evals]
    counts[:grad_evals] = get(counts,:gradients,0) + counts[:outer_grad_evals]
    # Report native direction solves. Separate assessments, continuations and
    # backend fallbacks are all included in the shared invocation cap.
    counts[:model_solves] = counts[:native_models]
    counts[:assessment_solves] = counts[:assessment_models]
    primary = max(0.,inclusive-assess_time)
    merge(copy(ledger.times), Dict(:native_model=>native_time,:assessment=>assess_time,
        :reference_replay=>replay_time,:time_model=>native_time,:time_assess=>assess_time,
        :primary=>primary,:inclusive=>inclusive))
end

function _euclidean_run(problem,x0,s,cfg,model,refine,direction_bounds,clock,track,callback,bits;
        retain_path=false,accepted_model_fn=nothing)
    started = clock()
    ledger = EuclideanLedger(;cfg.time_limit,cfg.inner_time_limit,cfg.maxcalls,clock)
    counts = _outer_counts!(ledger)
    native_time = 0.
    assess_time = 0.
    replay_time = 0.
    x = _outer_initial_point(problem,x0)
    path = retain_path ? [copy(x)] : nothing
    history = IterRecord[]
    reference_history = _EuclideanReferenceHistory(x)
    k = 0
    state = nothing
    reference_precision = (k=-1,bits=0)
    evidence = nothing
    last_native = nothing
    reference_cert = nothing
    method = s.method
    local_model = _outer_local_model(problem)
    quadratic = !(method in (:cg_armijo,:cg_nonmonotone))
    resolves = method in (:parameter,:regularization)
    beta = method == :chen_average ? 1//5 : 1.
    sigma = 1.
    liu_l = nothing

    function take_model(b,quad,assessment)
        euclidean_checkpoint!(ledger)
        get(counts,:model_calls,0) < cfg.maxcalls ||
            throw(ModelBudgetError(:fail_maxsolves,"model solve cap reached"))
        _euclidean_count!(counts,assessment ? :assessment_models : :native_models)
        tic = clock()
        g_before = get(counts,:support_evals,0)
        grad_before = get(counts,:gradients,0)
        try
            cert = _outer_call_model(model,problem,x,b,assessment;quadratic=quad,ledger,
                gap_abs=cfg.gap_abs,gap_rel=0.,max_precision=cfg.max_precision)
            euclidean_checkpoint!(ledger)
            _outer_check_model(problem,cert)
            cert
        finally
            seconds = max(0.,clock()-tic)
            if assessment
                assess_time += seconds
                _euclidean_count!(counts,:assessment_support_evals,get(counts,:support_evals,0)-g_before)
                _euclidean_count!(counts,:assessment_grad_evals,get(counts,:gradients,0)-grad_before)
            else
                native_time += seconds
            end
        end
    end

    function finish(flag,reason=String(flag))
        final_f = isnothing(state) || isnothing(state.F) ? nothing : _euclidean_midpoints(state.F)
        f_reason = method == :lipschitz ?
            "full-step method uses no objective values; benchmark observer evaluates the endpoint" : reason
        inclusive = max(0.,clock()-started)
        times = _outer_totals!(ledger,inclusive,native_time,assess_time,replay_time)
        primary = times[:primary]
        native_current = !isnothing(last_native) && last_native.k == k
        metrics = Dict{Symbol,Any}(:method=>method,:setting=>s.id,:reason=>reason,
            :counters=>copy(counts),:times=>times,:caps=>cfg,:primary_seconds=>primary,
            :inclusive_seconds=>inclusive,:time_model=>native_time,:time_assess=>assess_time,
            :final_vnorm=>native_current ? last_native.norm : nothing,
            :last_native_vnorm=>isnothing(last_native) ? nothing : last_native.norm,
            :last_native_iterate=>isnothing(last_native) ? nothing : last_native.k,
            :final_f=>final_f,:final_f_reason=>isnothing(final_f) ? f_reason : nothing,
            :liu_l=>liu_l)
        merge!(metrics,_outer_stopping_metrics(problem,evidence,reason))
        isnothing(path) || (metrics[:paths] = path)
        make_result(;converged=flag==(local_model ? :local_threshold_met : :success),
            iterations=k,f_evals=counts[:f_evals],cpu_time=primary,
            x,flag,history,metrics)
    end

    function remember(cert,b,source)
        if local_model
            # The actual value of the local quadratic model is observed only
            # at beta one. A tiny positive value can arise from roundoff.
            value = Float64(cert.value)
            evidence = (;measure=max(0.,-value),value,source,beta=b)
            return
        end
        lo,hi = b == 1 ? (_negate_bound(cert.upper),_negate_bound(cert.lower)) :
            _reference_criticality_interval(cert.lower,cert.upper,b)
        evidence = (;lower=lo,upper=hi,measure=hi,source,beta=b)
    end
    function bind_state(cert)
        if isnothing(state)
            if method == :lipschitz
                state = (;f=nothing,F=nothing)
            else
                f = _euclidean_eval(problem,x,counts,bits;smooth=true).f
                g = _euclidean_intervals(cert.base_g_bounds)
                state = _euclidean_initial_reference(f,g)
            end
        end
    end
    try
        if method == :lipschitz
            liu_l = _outer_liu_scale(problem,x,ledger,bits,cfg.max_precision)
            beta = inv(_exact_rational(liu_l))
        end
        reductions = 0
        while true
            euclidean_checkpoint!(ledger)
            method == :parameter && beta < COMPARATOR_DEFAULTS.beta_guard &&
                return finish(:numerical_guard,"model step parameter below safeguard")
            method == :regularization && sigma > COMPARATOR_DEFAULTS.sigma_guard &&
                return finish(:numerical_guard,"regularization above safeguard")
            g_before = get(counts,:support_evals,0)
            grad_before = get(counts,:gradients,0)
            native_failure = nothing
            cert = try
                take_model(beta,quadratic,false)
            catch err
                # If a non-reference model fails to certify, a beta-one solve
                # can still establish stationarity. Resource caps are terminal.
                !local_model && err isa ModelBudgetError &&
                    err.status in (:fail_inner_certificate,:numerical_error) &&
                    !(quadratic && beta==1) || rethrow()
                native_failure = err
                nothing
            end
            native_g = get(counts,:support_evals,0)-g_before
            native_grad = get(counts,:gradients,0)-grad_before
            if !isnothing(cert)
                last_native = (;k,norm=Float64(norm(cert.direction)))
                bind_state(cert)
                if quadratic
                    if beta == 1
                        reference_cert = cert
                        remember(cert,1,:native_beta_one)
                    elseif !local_model && isnothing(reference_cert)
                        remember(cert,beta,:native_converted)
                    end
                end
            end
            if !(quadratic && beta == 1)
                if !isnothing(reference_cert)
                    _euclidean_count!(counts,:assessment_reuses)
                elseif !local_model && quadratic && !isnothing(cert) &&
                        _assessment_unnecessary(_reference_criticality_lower(cert.upper,beta),cfg.tolerance)
                    _euclidean_count!(counts,:assessment_skips)
                else
                    reference_cert = take_model(1.,true,true)
                    remember(reference_cert,1,:assessment_beta_one)
                    bind_state(reference_cert)
                end
            end
            euclidean_checkpoint!(ledger)
            if !isnothing(reference_cert) && (local_model ? evidence.measure<=cfg.tolerance :
                    _criticality_success(reference_cert.lower,cfg.tolerance))
                key = local_model ? :local_measure : :criticality
                track && push!(history,IterRecord(k,counts[:f_evals],clock()-started,
                    Dict{Symbol,Any}(:terminal=>true,key=>evidence.measure)))
                return finish(local_model ? :local_threshold_met : :success)
            end
            isnothing(native_failure) || throw(native_failure)
            k == cfg.maxiter && return finish(:fail_maxit)
            if !local_model && quadratic && beta != 1 &&
                    _exact_rational(cert.upper)-_exact_rational(cert.lower) >
                    _exact_rational(cfg.gap_rel)*(-_exact_rational(cert.upper))
                tic = clock()
                g0 = get(counts,:support_evals,0)
                grad0 = get(counts,:gradients,0)
                try
                    cert = refine(cert;gap_rel=cfg.gap_rel)
                    euclidean_checkpoint!(ledger)
                    cert.status == :certified || throw(ModelBudgetError(cert.status,"relative gap refinement"))
                finally
                    native_time += max(0.,clock()-tic)
                    native_g += get(counts,:support_evals,0)-g0
                    native_grad += get(counts,:gradients,0)-grad0
                end
                last_native = (;k,norm=Float64(norm(cert.direction)))
                isnothing(reference_cert) && remember(cert,beta,:native_converted)
                _exact_rational(cert.upper)-_exact_rational(cert.lower) <=
                    _exact_rational(cfg.gap_rel)*(-_exact_rational(cert.upper)) ||
                    return finish(:fail_inner_certificate,"nonterminal native gap exceeds relative bound")
            end
            cert.upper < 0 || return finish(local_model ? :fail_inner_local : :fail_inner_certificate,
                "nonnegative model direction")
            get(counts,:model_calls,0) >= cfg.maxcalls && return finish(:fail_maxsolves)
            t = 1.
            stage = :leading
            while true
                euclidean_checkpoint!(ledger)
                f0 = counts[:f_evals]
                g0 = counts[:outer_support_evals]
                ref_f0 = counts[:reference_f_evals]
                ref_g0 = counts[:reference_g_evals]
                trial = nothing
                trial_bits = bits
                while isnothing(trial)
                    trial_bits = max(bits,cert.precision,
                        reference_precision.k == k ? reference_precision.bits : 0)
                    try
                        trial = setprecision(BigFloat,max(128,trial_bits)) do
                            _euclidean_trial(problem,x,cert,state,s,t,stage,counts,trial_bits)
                        end
                    catch err
                        !local_model && err isa ModelBudgetError &&
                            err.status == :unresolved_decision || rethrow()
                        levels = (128,256,512,1024)
                        retry_bits = trial_bits
                        can_refine = applicable(direction_bounds,cert)
                        native_current = !can_refine || cert.precision >= trial_bits
                        if reference_precision == (;k,bits=trial_bits) && native_current
                            index = findfirst(b->trial_bits < b <= cfg.max_precision,levels)
                            isnothing(index) && rethrow()
                            retry_bits = levels[index]
                        end
                        if cert.precision < retry_bits && can_refine
                            tic = clock()
                            before_g = get(counts,:support_evals,0)
                            before_grad = get(counts,:gradients,0)
                            try
                                # Re-enclose the very same displacement. A changed
                                # optimizer would invalidate the line search.
                                cert = direction_bounds(cert;bits=retry_bits)
                                euclidean_checkpoint!(ledger)
                                cert.precision >= retry_bits || throw(ModelBudgetError(
                                    :unresolved_decision,"fixed-direction refinement did not reach the requested precision"))
                            finally
                                native_time += max(0.,clock()-tic)
                                native_g += get(counts,:support_evals,0)-before_g
                                native_grad += get(counts,:gradients,0)-before_grad
                            end
                        end
                        # Tightening the current trial alone leaves the base
                        # and its entire nonmonotone recurrence at old precision.
                        tic = clock()
                        before_f = counts[:f_evals]
                        before_g = counts[:outer_support_evals]
                        try
                            state = _euclidean_replay_reference(problem,reference_history,s,
                                k,retry_bits,ledger;max_precision=cfg.max_precision)
                            reference_precision = (;k,bits=retry_bits)
                        finally
                            replay_time += max(0.,clock()-tic)
                            _euclidean_count!(counts,:reference_f_evals,counts[:f_evals]-before_f)
                            _euclidean_count!(counts,:reference_g_evals,counts[:outer_support_evals]-before_g)
                        end
                    end
                end
                if !trial.accepted
                    _euclidean_count!(counts,:rejected_trials)
                    _euclidean_count!(counts,:f_evals_rejected,
                        counts[:f_evals]-f0-(counts[:reference_f_evals]-ref_f0))
                    _euclidean_count!(counts,:g_evals_rejected,
                        counts[:outer_support_evals]-g0-(counts[:reference_g_evals]-ref_g0))
                    if resolves
                        _euclidean_count!(counts,:rejected_models)
                        _euclidean_count!(counts,:rejected_model_g_evals,native_g)
                        _euclidean_count!(counts,:rejected_model_grad_evals,native_grad)
                    end
                    euclidean_checkpoint!(ledger)
                    reductions == cfg.max_reductions && return finish(:fail_linesearch)
                    reductions += 1
                    if resolves
                        if method == :regularization
                            sigma *= 2
                            beta = inv(sigma)
                        else
                            beta *= .5
                        end
                        break
                    end
                    t = trial.next_t
                    stage = trial.stage
                    continue
                end
                accepted_bits = _outer_accepted_precision(problem,bits,trial_bits)
                g = if !isnothing(trial.g)
                    trial.g
                elseif t == 1
                    _euclidean_intervals(cert.endpoint_g_bounds)
                else
                    _outer_values(problem,trial.point,ledger,accepted_bits,cfg.max_precision;
                        support=true).g
                end
                old_x = x
                old_beta = beta
                prior_crit = isnothing(reference_cert) ? NaN : Float64(evidence.measure)
                next_state = method == :lipschitz ? (;f=nothing,F=nothing) :
                    _euclidean_reference(state,s,trial.f,g,t,_euclidean_intervals(cert.g_deltas))
                n1_endpoint = s.control == :N1 ? _outer_n1_endpoint(problem,x,cert.direction,t) : nothing
                accepted_point = _outer_accepted_point(problem,trial.point,accepted_bits,cfg.max_precision)
                euclidean_checkpoint!(ledger)
                _euclidean_count!(counts,:accepted_trials)
                _euclidean_count!(counts,:accepted_model_g_evals,native_g)
                _euclidean_count!(counts,:accepted_model_grad_evals,native_grad)
                _euclidean_count!(counts,:f_evals_accepted,
                    counts[:f_evals]-f0-(counts[:reference_f_evals]-ref_f0))
                _euclidean_count!(counts,:g_evals_accepted,
                    counts[:outer_support_evals]-g0-(counts[:reference_g_evals]-ref_g0))
                state = next_state
                x = accepted_point
                isnothing(accepted_model_fn) || accepted_model_fn(old_x,cert)
                isnothing(path) || push!(path,copy(x))
                _euclidean_remember_step!(reference_history,s.control,x,t,n1_endpoint)
                k += 1
                reference_cert = nothing
                evidence = nothing
                if s.beta_rule == :spectral
                    ss,sy = _outer_spectral_pair(problem,old_x,x,cert,counts)
                    beta,_ = _spectral_choice(P2_DEFAULTS,old_beta,ss,sy)
                elseif method == :parameter
                    beta = 1.
                elseif method == :regularization && trial.tr_state == :expanded
                    sigma = max(COMPARATOR_DEFAULTS.tr_minimum,.5sigma)
                    beta = inv(sigma)
                end
                track && push!(history,IterRecord(k-1,counts[:f_evals],clock()-started,
                    Dict{Symbol,Any}(:alpha=>t,:beta=>old_beta,:beta_next=>beta,
                        :reductions=>reductions,:reference=>isnothing(state.F) ? nothing :
                        _euclidean_midpoints(state.reference))))
                !isnothing(callback) && callback(k-1,prior_crit,cfg.maxiter)
                reductions = 0
                break
            end
        end
    catch err
        err isa InterruptException && rethrow()
        err isa ModelBudgetError && return finish(err.status,err.reason)
        finish(:numerical_error,sprint(showerror,err))
    end
end

function _euclidean_reference(state,s,f,g,t,g_delta)
    F = f + g
    control = s.control
    weight = state.weight
    window = state.window
    if control == :N1
        nu = (1 - IA.interval(BigFloat,.15)) .* (state.nu + state.f - f - t*g_delta)
        reference = F + nu
    elseif control in (:N2,:window)
        window = copy(window)
        push!(window,F)
        length(window) > 5 && popfirst!(window)
        reference = [_interval_max([v[i] for v in window]) for i in eachindex(F)]
        nu = reference - F
    elseif control in (:N3,:average)
        next_weight = 1 + IA.interval(BigFloat,.85)*weight
        reference = (IA.interval(BigFloat,.85)*weight*state.reference + F) / next_weight
        nu = reference - F
        weight = next_weight
    elseif control == :gumo
        reference = .5 * (state.reference + F)
        nu = reference - F
    else
        nu = zero.(F)
        reference = F
    end
    (; f,g,F,nu,reference,weight,window)
end
