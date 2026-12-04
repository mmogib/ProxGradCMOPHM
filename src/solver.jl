const P2_VERSION="1.2.6"
const P2_DEFAULTS=(beta=1.0,gamma=0.5,sigma=1e-4,eta=0.15,memory=4,
    theta=0.85,control=:N0,initialization=:G0,fixed_alpha=0.5,
    alpha_min=1e-4,expansion=1.0,gap_abs=1e-7,gap_rel=0.01,
    tolerance=1e-6,maxiter=2000,maxcalls=10000,time_limit=120.0,
    inner_time_limit=30.0,max_reductions=60,max_precision=1024,rate_mode=false,
    beta_rule=:fixed,beta_min=1e-4,beta_max=1e4)

struct P2Config
    values::NamedTuple
    function P2Config(;kwargs...)
        unknown=setdiff(keys(kwargs),keys(P2_DEFAULTS))
        isempty(unknown) || throw(ArgumentError("unknown solver settings: $unknown"))
        p=merge(P2_DEFAULTS,(;kwargs...))
        isfinite(p.beta) && p.beta>0 && 0<p.gamma<1 && 0<p.sigma<1 && 0<p.eta<=1 &&
            p.memory>=0 && 0<=p.theta<1 && 0<p.alpha_min<=1 &&
            0<p.fixed_alpha<=1 && 0<=p.expansion<=1 &&
            p.gap_abs>0 && p.gap_rel>=0 && p.tolerance>0 &&
            p.maxiter>=0 && p.maxcalls>0 && p.time_limit>0 &&
            p.inner_time_limit>0 && p.max_reductions>=0 ||
            throw(ArgumentError("invalid solver parameters"))
        p.control in (:N0,:N1,:N2,:N3) || throw(ArgumentError("invalid control"))
        p.initialization in (:G0,:G1,:G2) || throw(ArgumentError("invalid initialization"))
        p.max_precision in (53,128,256,512,1024) || throw(ArgumentError("invalid precision cap"))
        p.beta_rule in (:fixed,:last_step,:spectral) || throw(ArgumentError("invalid beta rule"))
        isfinite(p.beta_min) && isfinite(p.beta_max) && 0<p.beta_min<=p.beta_max ||
            throw(ArgumentError("invalid beta bounds"))
        (p.beta_rule==:fixed || p.beta_min<=p.beta<=p.beta_max) ||
            throw(ArgumentError("initial beta is outside adaptive bounds"))
        new(p)
    end
end
Base.getproperty(p::P2Config,s::Symbol)=s==:values ? getfield(p,:values) : getproperty(getfield(p,:values),s)
function initial_alpha(p::P2Config,previous,k)
    p.initialization==:G0 && return 1.0
    p.initialization==:G1 && return p.fixed_alpha
    k==0 ? 1.0 : max(p.alpha_min,min(1.0,p.gamma^(-p.expansion)*previous))
end
"""A precision cache whose type does not encode the complete control history."""
struct _CachedVector <: Function
    # Deliberately abstract: a type parameter here would encode predecessor types.
    evaluate::Function
    cache::Dict{Int,Any}
    checkpoint::Union{Nothing,Function}
end
_cached_vector(f::Function;checkpoint=nothing)=_CachedVector(f,Dict{Int,Any}(),checkpoint)
function (oracle::_CachedVector)(bits::Int)
    haskey(oracle.cache,bits) && return oracle.cache[bits]
    oracle.checkpoint!==nothing && oracle.checkpoint()
    value=oracle.evaluate(bits)
    oracle.checkpoint!==nothing && oracle.checkpoint()
    oracle.cache[bits]=value
    value
end
function _interval_max(values)
    a=first(values)
    a isa IA.Interval || return maximum(values)
    T=typeof(IA.inf(a))
    IA.interval(T,maximum(IA.inf,values),maximum(IA.sup,values))
end
function _interval_min(values)
    a=first(values); T=typeof(IA.inf(a))
    IA.interval(T,minimum(IA.inf,values),minimum(IA.sup,values))
end
function _as_intervals(bounds,bits)
    interval_scope(bits) do C,T
        [IA.interval(T,b[1],b[2]) for b in bounds]
    end
end
function _model_values(r,bits,config)
    if bits>r.precision
        refine_certificate!(r,bits)
    end
    interval_scope(bits) do C,T
        IA.interval(T,r.value_lower,r.upper),[IA.interval(T,b[1],b[2]) for b in r.deltas]
    end
end
function _norm_bounds(v,bits=128)
    interval_scope(bits) do C,T
        _bounds(sqrt(_sq(C.(v.xi))+_sq(C.(v.w))))
    end
end
_criticality_success(lower,tolerance)=_exact_rational(lower)>=-_exact_rational(tolerance)
"""Outward lower bound on reference criticality from the native model's upper bound."""
function _reference_criticality_lower(upper,beta)
    interval_scope(128) do C,T
        scale=beta>1 ? inv(C(beta)) : C(1)
        # BigFloat unary negation uses the active precision. Preserve the
        # certified endpoint's precision before entering interval arithmetic.
        _bounds(scale*C(_negate_bound(upper)))[1]
    end
end
_assessment_unnecessary(lower,tolerance)=
    _exact_rational(lower)>_exact_rational(tolerance)

"""Outward reference criticality enclosure from an original-model certificate."""
function _reference_criticality_interval(lower,upper,beta)
    _exact_rational(lower)<=_exact_rational(upper) || throw(ArgumentError("reversed model interval"))
    isfinite(beta) && beta>0 || throw(ArgumentError("invalid model beta"))
    interval_scope(128) do C,T
        inverse=inv(C(beta))
        low_scale=beta>1 ? inverse : C(1)
        high_scale=beta<1 ? inverse : C(1)
        (_bounds(low_scale*C(_negate_bound(upper)))[1],
            _bounds(high_scale*C(_negate_bound(lower)))[2])
    end
end

_criticality_point_equal(a,b)=a!==nothing && b!==nothing &&
    _exact_rational.(a.s)==_exact_rational.(b.s) && _exact_rational.(a.z)==_exact_rational.(b.z)

function _unavailable_criticality_fields(reason)
    Dict{Symbol,Any}(:final_current_interval_available=>false,
        :final_crit_lower=>nothing,:final_crit_upper=>nothing,
        :final_criticality_source=>:unavailable,:final_criticality_beta=>nothing,
        :final_criticality_parameter_name=>nothing,:final_criticality_parameter=>nothing,
        :final_criticality_iterate=>nothing,:final_criticality_point=>nothing,
        :final_criticality_point_matches=>false,:final_criticality_theta_lower=>nothing,
        :final_criticality_theta_upper=>nothing,
        :current_interval_reason=>reason)
end

function _final_criticality_fields(x,k;reference,reference_k,reference_point,
        native,native_k,native_point,native_beta,native_parameter_name,native_parameter,reason)
    fields=_unavailable_criticality_fields("no certified solve at the exact final point: $reason")
    ref_current=reference!==nothing && reference.status==:certified && reference_k==k &&
        _criticality_point_equal(reference_point,x)
    native_current=native!==nothing && native.status==:certified && native_k==k &&
        _criticality_point_equal(native_point,x)
    (ref_current || native_current) || return fields
    cert=ref_current ? reference : native
    source_beta=ref_current ? 1.0 : native_beta
    lo,hi=ref_current ? (_negate_bound(cert.upper),_negate_bound(cert.lower)) :
        _reference_criticality_interval(cert.lower,cert.upper,source_beta)
    point=ref_current ? reference_point : native_point
    merge!(fields,Dict(:final_current_interval_available=>true,:final_crit_lower=>lo,
        :final_crit_upper=>hi,:final_criticality_source=>ref_current ? :reference_beta_one : :native_converted,
        :final_criticality_beta=>source_beta,
        :final_criticality_parameter_name=>ref_current ? :beta : native_parameter_name,
        :final_criticality_parameter=>ref_current ? 1.0 : native_parameter,
        :final_criticality_iterate=>k,:final_criticality_point=>Dict(:s=>point.s,:z=>point.z),
        :final_criticality_point_matches=>true,:final_criticality_theta_lower=>cert.lower,
        :final_criticality_theta_upper=>cert.upper,:current_interval_reason=>nothing))
    fields
end
function _intersection(a,b)
    lo=max(_lower(a),_lower(b)); hi=min(_upper(a),_upper(b))
    lo<=hi || throw(ModelBudgetError(:control_violation,"inconsistent control enclosures"))
    IA.interval(typeof(IA.inf(a)),lo,hi)
end
function _nonnegative_interval(a)
    _upper(a)>=0 || throw(ModelBudgetError(:control_violation,"negative control witness"))
    IA.interval(typeof(IA.inf(a)),max(zero(_lower(a)),_lower(a)),_upper(a))
end

"""Componentwise admissibility witness; identities remove interval dependency at equality."""
function _control_certificate(control,c,a,nu,eta,chord;ratios=nothing,full_objective=false)
    any(_upper(t)<0 for t in vcat(full_objective ? Any[] : c,a,nu)) &&
        return (:control_violation,Any[])
    (_upper(eta)<0 || _lower(eta)>1 || any(_upper(t)<0 for t in chord)) &&
        return (:control_violation,Any[])
    all(_lower(t)>0 for t in (full_objective ? a : c)) || return (:unresolved_decision,Any[])
    all(_lower(t)>=0 for t in nu) || return (:unresolved_decision,Any[])
    _lower(eta)>=0 && _upper(eta)<=1 || return (:unresolved_decision,Any[])
    C=x->IA.interval(typeof(IA.inf(first(c))),x)
    slack=if control==:N0
        fill(C(0),length(c))
    elseif control==:N1
        [(C(1)-eta)*(ch isa IA.Interval ? ch : C(ch)) for ch in chord]
    elseif control==:N3
        fill(C(0),length(c))
    else
        # eta=min ratios exactly, hence each difference is nonnegative even at ties.
        [_nonnegative_interval(ratios[i]-eta)*a[i] for i in eachindex(a)]
    end
    all(_lower(t)>=0 for t in slack) ? (:valid,slack) : (:unresolved_decision,slack)
end
function _zero_reference(m;checkpoint=nothing)
    _cached_vector(bits->interval_scope((C,T)->fill(C(0),m),bits);checkpoint)
end

function _trial_smooth(prob,x,v,alpha,point,bits,ledger)
    interval_scope(bits) do C,T
        _count!(ledger,:exp_calls)
        nominal=hyperbolic_exp(C.(x.s),C.(v.xi),C(alpha))
        s=[IA.interval(T,min(IA.inf(nominal[j]),_lower(C(point.s[j]))),
                        max(IA.sup(nominal[j]),_upper(C(point.s[j]))))
            for j in eachindex(nominal)]
        _count!(ledger,:f_evals_scalar,prob.m)
        _smooth_values(prob,s,C.(point.z),C)
    end
end

"""Solve the core P2 method. Experiment orchestration is deliberately separate."""
function solve_p2(prob::P2Problem,x0::ProductPoint;config=nothing,
        track::Bool=false,callback=nothing,penalty_hook=nothing,clock=time_ns)
    _solve_p2(prob,x0;config,track,callback,penalty_hook,clock)
end

function _solve_p2(prob::P2Problem,x0::ProductPoint;config=nothing,
        track::Bool=false,callback=nothing,penalty_hook=nothing,clock=time_ns,
        model_solve_fn=solve_model,comparator=:E,oracle_trace=nothing,oracle_log_dir=nothing)
    p=config===nothing ? (prob.polytopes===nothing ? P2Config() :
        P2Config(time_limit=600.0,inner_time_limit=120.0)) : config
    ledger=EvalLedger(;penalty_hook,oracle_trace,oracle_log_dir)
    initial_state=Dict(:model_events=>length(ledger.model_events),:support_states=>length(ledger.support_states),
        :support_cache=>length(ledger.support_cache),:g_cache=>length(ledger.g_cache))
    is_comparator=comparator!=:E
    is_r=comparator in (:R_fixed,:R_spectral)
    is_p=comparator in (:P_fixed,:P_spectral)
    is_tr=comparator==:TR; is_liu=comparator==:Liu
    ledger.support_gap=Float64(p.gap_abs)/(64prob.m)
    ledger.support_max_precision=p.max_precision
    started=clock(); time_assess=0.0; time_model=0.0; time_trials=0.0
    deadline_origin=_deadline_clock_origin(clock,started)
    _begin_deadline_run!(ledger,p.time_limit;model_cap_seconds=p.inner_time_limit,
        started_ns=deadline_origin===nothing ? UInt64(0) : deadline_origin,
        observe_stages=deadline_origin!==nothing,
        clock_scope=deadline_origin===nothing ? :engine_snapshot : :monotonic_wall)
    time_controls=0.0; time_refine=0.0; time_certify=0.0; audit_certify=0.0; time_beta=0.0
    history=IterRecord[]; trials=Dict{Symbol,Any}[]; calls=Dict{Symbol,Any}[]
    assessment_skips=Dict{Symbol,Any}[]
    tr_ratios=Dict{Symbol,Any}[]; sigma_history=Float64[1.0]
    accepted_betas=Float64[]; tr_sigma=1.0; tr_sigma_next=1.0
    liu_info=nothing; attempt=0
    model_cache=is_p || is_tr || is_liu ? _comparator_model_cache(prob,x0,ledger) : nothing
    model_problem_count=0
    problem_refs=ModelCertificate[]
    model_rows=IdDict{ModelCertificate,Dict{Symbol,Any}}()
    x=deepcopy(x0); accepted=0; previous=1.0; lastref=nothing; beta=p.beta
    ledger.counts[:beta_grad_evals]=0; ledger.counts[:parallel_transport_calls]=0
    ledger.counts[:assessment_skips]=0
    if is_comparator
        for key in (:native_attempts,:assessment_reuses,:smooth_gradient_reuses,
                :p_rejected_models,:tr_unsuccessful,:liu_objective_increases,
                :f_evals_accepted,:g_evals_accepted_trials,:g_evals_rejected_trials,
                :r_trial_g_evals)
            ledger.counts[key]=0
        end
    end
    time_accepted_f=0.0; time_rejected_f=0.0; time_accepted_g=0.0; time_rejected_g=0.0
    lastnative=nothing; lastassessment=nothing; lastref_k=nothing; native_k=nothing
    lastref_point=nothing
    reporting_native=nothing;reporting_native_k=nothing;reporting_native_point=nothing
    reporting_reference=nothing
    reporting_native_beta=nothing;reporting_parameter_name=nothing;reporting_parameter=nothing
    gapmax=big(0); khit=nothing; nonmonotone=0
    last_checkpoint=:initialization
    cache_oracle(f::Function)=_cached_vector(f;checkpoint=()->_check_budget(ledger))
    function check_phase!(name)
        last_checkpoint=name
        _check_budget(ledger)
    end
    bits0=53
    F=cache_oracle(b->interval_values(prob,x0,b;ledger,include_g=true,phase=:base))
    f=cache_oracle(b->interval_values(prob,x0,b;ledger))
    nu=_zero_reference(prob.m;checkpoint=()->_check_budget(ledger))
    window=Function[F]; Cref=F; Qref=big(1)//big(1)
    prob.polytopes===nothing && (F(bits0); f(bits0))
    elapsed()=(clock()-started)/1e9
    timedout()=elapsed()>=p.time_limit
    ledger.call_limit=p.maxcalls
    ledger.budget_check=()->(timedout() && throw(ModelBudgetError(:fail_time,
        "inclusive run time cap at $last_checkpoint")))
    function record_model(r,k,phase,seconds)
        push!(problem_refs,r)
        push!(calls,Dict(:k=>k,:status=>r.status,:phase=>phase,:beta=>phase==:assessment ? 1.0 : beta,
            :problem_id=>ledger.model_context[:problem_id],
            :backend=>r.backend,:gap=>r.gap,:precision=>r.precision,
            :inner_iters=>r.inner_iters,:continuations=>r.continuations,
            :elapsed=>seconds,:lower=>r.lower,:upper=>r.upper))
        is_comparator && merge!(last(calls),Dict(:attempt=>attempt,:rejected=>false,
            :accepted=>false,:value_lower=>r.value_lower,:omega=>copy(r.omega),
            :direction=>Dict(:xi=>copy(r.direction.xi),:w=>copy(r.direction.w))))
        is_comparator && (model_rows[r]=last(calls))
    end
    function model_values(r,bits)
        !is_comparator && return _model_values(r,bits,p)
        before=copy(ledger.counts)
        g_before=ledger.support_seconds+ledger.penalty_seconds
        try
            _model_values(r,bits,p)
        finally
            row=get(model_rows,r,nothing)
            if row!==nothing
                for key in (:f_evals_scalar,:g_evals,:grad_evals)
                    target=key==:f_evals_scalar ? :f_evals : key
                    row[target]=get(row,target,0)+ledger.counts[key]-before[key]
                end
                row[:g_seconds]=get(row,:g_seconds,0.0)+
                    ledger.support_seconds+ledger.penalty_seconds-g_before
            end
        end
    end
    function finish(flag;reason=string(flag))
        _close_support!(ledger)
        for (row,r) in zip(calls,problem_refs)
            merge!(row,Dict(:status=>r.status,:backend=>r.backend,:gap=>r.gap,
                :precision=>r.precision,:inner_iters=>r.inner_iters,
                :continuations=>r.continuations,:elapsed=>r.elapsed,
                :lower=>r.lower,:upper=>r.upper))
            if is_comparator
                row[:value_lower]=r.value_lower
                row[:elapsed]+=get(row,:base_elapsed,0.0)
            end
        end
        for event in ledger.model_events
            _finalize_model_event!(event)
            event[:status]==:started && (event[:status]=flag)
        end
        for trial in trials
            if haskey(trial,:_started_ns)
                trial[:elapsed]=(time_ns()-pop!(trial,:_started_ns))/1e9
                trial[:status]=flag
            end
        end
        metrics=Dict{Symbol,Any}(ledger.counts)
        metrics[:cache_initial_state]=initial_state
        ledger.oracle_trace!==nothing && (metrics[:oracle_trace]=ledger.oracle_trace)
        metrics[:maximum_precision_used]=ledger.maximum_precision_used
        metrics[:beta_rule]=p.beta_rule; metrics[:beta_final]=beta; metrics[:time_beta]=time_beta
        metrics[:status]=flag; metrics[:time_total]=max(0.0,elapsed()-time_assess)
        metrics[:budget_checkpoint]=last_checkpoint
        metrics[:time_inclusive]=elapsed(); metrics[:time_assess]=time_assess
        # Reuse the inclusive snapshot: diagnostic reads must not advance an
        # injected method clock or introduce another budget checkpoint.
        merge!(metrics,_deadline_metrics(ledger;checkpoint=last_checkpoint,
            now_ns=ledger.deadline_run[:started_ns]+round(UInt64,metrics[:time_inclusive]*1e9)))
        metrics[:time_model]=time_model+ledger.extra_refine_seconds
        metrics[:time_certify]=max(0.0,ledger.certify_seconds-audit_certify)
        metrics[:time_trials_f]=time_trials; metrics[:time_controls]=time_controls
        metrics[:time_endpoint_refinement]=ledger.extra_refine_seconds
        metrics[:time_support]=ledger.support_seconds
        metrics[:support_calls_detail]=ledger.support_events
        metrics[:gap_max]=gapmax
        metrics[:model_inner_iters]=_model_iteration_total(ledger.model_events)
        metrics[:model_inner_iters_complete]=metrics[:model_inner_iters]!==nothing
        metrics[:crit_upper]=lastref===nothing ? nothing : _negate_bound(lastref.lower)
        metrics[:crit_lower]=lastref===nothing ? nothing : _negate_bound(lastref.upper)
        metrics[:certificate_iterate]=lastref_k
        metrics[:certificate_current]=lastref_k!==nothing && lastref_k==accepted
        metrics[:certificate_point]=lastref_point===nothing ? nothing :
            Dict(:s=>lastref_point.s,:z=>lastref_point.z)
        metrics[:vnorm_final]=lastnative===nothing ? nothing :
            _norm_bounds(lastnative.direction,min(128,p.max_precision))[2]
        metrics[:native_direction_iterate]=native_k
        metrics[:assessment_vnorm]=lastassessment===nothing ? nothing :
            _norm_bounds(lastassessment.direction,min(128,p.max_precision))[2]
        metrics[:k_vnorm_hit]=khit; metrics[:nonmonotone_accepts]=nonmonotone
        metrics[:trial_records]=trials; metrics[:model_calls_detail]=ledger.model_events
        metrics[:model_problems_detail]=calls
        metrics[:assessment_skip_records]=assessment_skips
        metrics[:termination_reason]=reason; metrics[:rate_complete]=p.rate_mode && accepted==p.maxiter
        # Reporting only: all elapsed snapshots above are already fixed. This
        # adds no oracle, clock read, status decision or evaluation counter.
        merge!(metrics,_final_criticality_fields(x,accepted;reference=reporting_reference,
            reference_k=lastref_k,reference_point=lastref_point,native=reporting_native,
            native_k=reporting_native_k,native_point=reporting_native_point,
            native_beta=reporting_native_beta,native_parameter_name=reporting_parameter_name,
            native_parameter=reporting_parameter,reason))
        if is_comparator
            metrics[:method]=comparator; metrics[:p_beta_accepted]=accepted_betas
            metrics[:tr_sigma]=sigma_history; metrics[:tr_ratio_records]=tr_ratios
            metrics[:time_trials_f_accepted]=time_accepted_f
            metrics[:time_trials_f_rejected]=time_rejected_f
            metrics[:time_trials_g_accepted]=time_accepted_g
            metrics[:time_trials_g_rejected]=time_rejected_g
            metrics[:r_trial_g_time]=time_rejected_g
            metrics[:time_trials_f]=sum(get(row,:time_f,0.0) for row in trials;init=0.0)
            metrics[:time_trials_g]=sum(get(row,:time_g,0.0) for row in trials;init=0.0)
            metrics[:native_direction]=lastnative===nothing ? nothing :
                Dict(:xi=>copy(lastnative.direction.xi),:w=>copy(lastnative.direction.w))
            metrics[:native_weights]=lastnative===nothing ? nothing : copy(lastnative.omega)
            metrics[:native_certificate_current]=native_k==accepted
            metrics[:assessment_skip_current]=any(row[:k]==accepted for row in assessment_skips)
            for (name,predicate) in ((:accepted,row->get(row,:accepted,false)),
                    (:rejected,row->get(row,:rejected,false)))
                selected=filter(predicate,calls)
                metrics[Symbol(:g_evals_,name,:_models)]=sum(get(row,:g_evals,0) for row in selected;init=0)
                metrics[Symbol(:f_evals_,name,:_models)]=sum(get(row,:f_evals,0) for row in selected;init=0)
                metrics[Symbol(:time_model_,name)]=sum(get(row,:elapsed,0.0) for row in selected;init=0.0)
                metrics[Symbol(:time_model_g_,name)]=sum(get(row,:g_seconds,0.0) for row in selected;init=0.0)
            end
            if liu_info!==nothing
                metrics[:liu_l]=liu_info.l; metrics[:liu_L]=liu_info.L
                metrics[:liu_kind]=liu_info.kind; metrics[:liu_inputs]=liu_info.inputs
            end
        end
        make_result(converged=flag==:success,iterations=accepted,
            f_evals=ledger.counts[:f_evals_scalar],cpu_time=metrics[:time_total],
            x=x,flag=flag,history=history,metrics=metrics)
    end
    function solve_at_current(;kwargs...)
        if model_cache===nothing || model_solve_fn!==solve_model
            return model_solve_fn(prob,x;kwargs...)
        end
        _cached_comparator_solve(prob,model_cache;kwargs...)
    end
    function terminal_record(r,k)
        if track
            push!(history,IterRecord(k,ledger.counts[:f_evals_scalar],elapsed()-time_assess,
                Dict{Symbol,Any}(:accepted=>false,:status=>:terminal,
                    :beta=>beta,:beta_rule=>p.beta_rule,
                    :theta_lower=>r.lower,:theta_upper=>r.upper,
                    :F=>[_bounds(v) for v in F(r.precision)],
                    :nu=>[_bounds(v) for v in nu(r.precision)])))
        end
    end
    try
        if is_liu
            check_phase!(:liu_parameter)
            liu_info=liu_parameter(prob,x;ledger)
            check_phase!(:liu_parameter_done)
            liu_info.l===nothing && return finish(:unavailable;reason="no prescribed finite C1 parameter")
            isfinite(liu_info.l) && liu_info.l>0 || return finish(:numerical_guard;reason="nonfinite Liu parameter")
            beta=inv(liu_info.l)
        end
        while accepted<=p.maxiter
            k=accepted
            last_checkpoint=:iteration
            timedout() && return finish(:fail_time)
            ledger.counts[:model_calls]>=p.maxcalls && return finish(:fail_maxsolves)
            native=nothing
            is_p && beta<COMPARATOR_DEFAULTS.beta_guard &&
                return finish(:numerical_guard;reason="P beta below guard")
            is_tr && tr_sigma>COMPARATOR_DEFAULTS.sigma_guard &&
                return finish(:numerical_guard;reason="TR sigma above guard")
            counts_before=is_comparator ? copy(ledger.counts) : nothing
            g_seconds_before=ledger.support_seconds+ledger.penalty_seconds
            primary_base_seconds=0.0
            primary_base_observer_seconds=0.0
            if k==0 && beta!=1 && prob.polytopes!==nothing
                # Initial support values and their budget belong to primary work.
                check_phase!(:initial_support)
                base_started=clock(); old_deadline=ledger.inner_deadline_ns
                ledger.model_context=Dict(:k=>k,:phase=>:native,:beta=>beta,
                    :problem_id=>model_problem_count+1)
                base_deadline_scope=_begin_deadline_model!(ledger,p.inner_time_limit;
                    started_ns=_deadline_clock_origin(clock,base_started))
                ledger.inner_deadline_ns=time_ns()+UInt64(ceil(p.inner_time_limit*1e9))
                try
                    _support_values(prob,x.z,53;ledger,phase=:model_base)
                finally
                    primary_base_seconds=(clock()-base_started)/1e9
                    time_model+=primary_base_seconds
                    ledger.inner_deadline_ns=old_deadline
                    _end_deadline_model!(ledger,base_deadline_scope)
                    primary_base_observer_seconds=base_deadline_scope.state[:elapsed_seconds]
                end
            end
            lastnative=nothing; native_k=nothing
            model_problem_count+=1
            ledger.model_context=Dict(:k=>k,:phase=>:native,:beta=>beta,
                :problem_id=>model_problem_count)
            is_comparator && (ledger.model_context[:attempt]=attempt; _count!(ledger,:native_attempts))
            check_phase!(:native_model)
            ts=clock(); sec=0.0; native_failure=nothing
            ledger.deadline_model_prefix=primary_base_observer_seconds
            try
                native=solve_at_current(;beta=beta,gap_abs=p.gap_abs,
                    gap_rel=beta==1 ? 0.0 : p.gap_rel,
                    time_limit=min(max(0.001,p.inner_time_limit-primary_base_seconds),
                        max(0.001,p.time_limit-elapsed())),
                    max_precision=p.max_precision,ledger)
            catch err
                # An inner failure before a certificate exists may still leave
                # enough global budget for the reference assessment.
                (err isa InterruptException || beta==1) && rethrow()
                native_failure=err isa ModelBudgetError ? err :
                    ModelBudgetError(:numerical_error,sprint(showerror,err))
            finally
                sec=(clock()-ts)/1e9; time_model+=sec
                ledger.deadline_model_prefix=0.0
            end
            if native!==nothing
                record_model(native,k,:native,sec)
                if native.status==:certified
                    lastnative=native; native_k=k
                    reporting_native=(lower=native.lower,upper=native.upper,status=:certified)
                    reporting_native_k=k;reporting_native_point=deepcopy(x)
                    reporting_native_beta=beta
                    reporting_parameter_name=is_tr ? :sigma : is_liu ? :l : :beta
                    reporting_parameter=is_tr ? tr_sigma : is_liu ? liu_info.l : beta
                    native.finalized=true
                    gapmax=max(gapmax,native.gap)
                    if beta==1
                        lastref=native; lastref_k=k; lastref_point=deepcopy(x)
                        reporting_reference=(lower=native.lower,upper=native.upper,status=:certified)
                    end
                end
            end
            native_row=native===nothing ? nothing : last(calls)
            if is_comparator && native_row!==nothing
                for key in (:f_evals_scalar,:g_evals,:grad_evals)
                    target=key==:f_evals_scalar ? :f_evals : key
                    native_row[target]=ledger.counts[key]-counts_before[key]
                end
                native_row[:g_seconds]=ledger.support_seconds+ledger.penalty_seconds-g_seconds_before
                native_row[:base_elapsed]=primary_base_seconds
            end
            beta!=1 && timedout() && return finish(:fail_time)
            reference_lower=nothing; skip_assessment=false
            reuse_assessment=is_comparator && beta!=1 && lastref_k==k
            reuse_assessment && _count!(ledger,:assessment_reuses)
            if beta!=1 && !reuse_assessment && native!==nothing && native.status==:certified
                reference_lower=_reference_criticality_lower(native.upper,beta)
                skip_assessment=_assessment_unnecessary(reference_lower,p.tolerance)
                if skip_assessment
                    _count!(ledger,:assessment_skips)
                    push!(assessment_skips,Dict{Symbol,Any}(:k=>k,:beta=>beta,:upper=>native.upper,
                        :lower=>reference_lower,:tolerance=>p.tolerance))
                    is_comparator && merge!(last(assessment_skips),Dict(
                        :attempt=>attempt,:problem_id=>native_row[:problem_id]))
                end
            end
            if beta!=1 && !skip_assessment && !reuse_assessment
                ledger.counts[:model_calls]>=p.maxcalls && return finish(:fail_maxsolves)
                check_phase!(:assessment_model)
                model_problem_count+=1
                ledger.model_context=Dict(:k=>k,:phase=>:assessment,:beta=>1.0,
                    :problem_id=>model_problem_count)
                ts=clock(); cert0=ledger.certify_seconds
                audit=nothing; sec=0.0
                try
                    audit=solve_at_current(;beta=1.0,gap_abs=p.gap_abs,
                        time_limit=min(p.inner_time_limit,max(0.001,p.time_limit-elapsed())),
                        max_precision=p.max_precision,ledger)
                finally
                    sec=(clock()-ts)/1e9; time_assess+=sec
                    audit_certify+=ledger.certify_seconds-cert0
                end
                record_model(audit,k,:assessment,sec)
                if audit.status!=:certified
                    native_failure!==nothing &&
                        return finish(native_failure.status;reason=native_failure.reason)
                    native!==nothing && native.status!=:certified && return finish(native.status)
                    return finish(audit.status)
                end
                lastref=audit; lastassessment=audit; lastref_k=k
                reporting_reference=(lower=audit.lower,upper=audit.upper,status=:certified)
                lastref_point=deepcopy(x); gapmax=max(gapmax,audit.gap)
                timedout() && return finish(:fail_time)
                if !p.rate_mode && _criticality_success(audit.lower,p.tolerance)
                    terminal_record(audit,k)
                    timedout() && return finish(:fail_time)
                    return finish(:success)
                end
            end
            native_failure!==nothing && return finish(native_failure.status;reason=native_failure.reason)
            native.status==:certified || return finish(native.status)
            timedout() && return finish(:fail_time)
            native_norm_bounds=_norm_bounds(native.direction,min(128,p.max_precision))
            normv=native_norm_bounds[2]
            _exact_rational(normv)<=Rational{BigInt}(1,1000000) && khit===nothing && (khit=k)
            current_reference=lastref_k==k
            current_reference && lastref.lower>0 &&
                return finish(:numerical_error;reason="positive model lower bound")
            if !p.rate_mode && current_reference && _criticality_success(lastref.lower,p.tolerance)
                terminal_record(native,k)
                timedout() && return finish(:fail_time)
                return finish(:success)
            end
            if p.rate_mode && iszero(native.lower) && iszero(native.upper)
                terminal_record(native,k)
                timedout() && return finish(:fail_time)
                return finish(:success;reason="certified exact zero")
            end
            k==p.maxiter && (terminal_record(native,k); return finish(:fail_maxit))
            ledger.counts[:model_calls]>=p.maxcalls && return finish(:fail_maxsolves)
            native.upper<0 || return finish(:fail_inner_certificate;reason="nonnegative numerical direction")
            v=native.direction; alpha0=initial_alpha(p,previous,k)
            point=nothing; alpha=alpha0; trial_f=nothing; ellaccepted=0; decision=false
            ratio_bounds=nothing; ratio_state=nothing
            for ell in 0:(is_p || is_tr || is_liu ? 0 : p.max_reductions)
                last_checkpoint=:trial
                alpha=alpha0*p.gamma^ell
                state=:unresolved; margin_bounds=nothing
                trial_f_evals=0; trial_precision=53; trial_g_evals=0
                trial_g_requests=0; trial_g_reuses=0
                trial_f_seconds=0.0; trial_g_seconds=0.0
                trial_row=Dict{Symbol,Any}(:k=>k,:trial_id=>is_p || is_tr ? attempt : ell,:alpha=>alpha,
                    :status=>:started,:precision=>53,:margin_bounds=>nothing,:f_evals=>0,
                    :_started_ns=>time_ns())
                push!(trials,trial_row)
                is_comparator && merge!(trial_row,Dict(:attempt=>attempt,:beta=>beta,
                    :ell=>ell,:g_evals=>0,:g_requests=>0,:g_cache_hits=>0))
                for bits in (53,128,256,512,1024)
                    bits>p.max_precision && break
                    trial_precision=bits
                    trial_row[:precision]=bits
                    timedout() && return finish(:fail_time)
                    ledger.counts[:model_calls]>=p.maxcalls && return finish(:fail_maxsolves)
                    if bits>native.precision
                        model_values(native,bits)
                    end
                    _count!(ledger,:exp_calls)
                    point=product_step(x,v.xi,v.w,alpha;bits=max(128,bits))
                    tf=clock(); extra0=ledger.extra_refine_seconds
                    g_seconds_before=trial_g_seconds
                    ft=nothing; margins=nothing
                    trial_f_evals+=prob.m
                    trial_row[:f_evals]=trial_f_evals
                    try
                        ft=_trial_smooth(prob,x,v,alpha,point,bits,ledger)
                        Q,delta=model_values(native,bits)
                        if is_r || is_tr || is_liu
                            tg=clock(); g0=ledger.counts[:g_evals]
                            requests0=ledger.counts[:g_requests]; hits0=ledger.counts[:g_cache_hits]
                            gt=nothing
                            try
                                gt=interval_scope(bits) do C,T
                                    alpha==1 ? _g_values(prob,x.z,C;ledger,phase=:model_base)+delta :
                                        _g_values(prob,point.z,C;ledger,phase=:comparator_trial)
                                end
                            finally
                                trial_g_seconds+=(clock()-tg)/1e9
                                trial_g_evals+=ledger.counts[:g_evals]-g0
                                trial_g_requests+=ledger.counts[:g_requests]-requests0
                                trial_g_reuses+=ledger.counts[:g_cache_hits]-hits0
                                trial_row[:g_evals]=trial_g_evals
                                trial_row[:g_requests]=trial_g_requests
                                trial_row[:g_cache_hits]=trial_g_reuses
                            end
                            if is_tr
                                ratio=interval_scope(bits) do C,T
                                    # The cached endpoint difference cancels the base g exactly.
                                    _tr_ratio(f(bits),ft+delta,Q)
                                end
                                ratio_state=_tr_ratio_decision(ratio)
                                ratio_bounds=ratio===nothing ? nothing : _bounds(ratio)
                                trial_row[:tr_ratio]=ratio_bounds
                                trial_row[:tr_ratio_status]=ratio_state
                                margins=interval_scope(bits) do C,T
                                    [ratio===nothing ? IA.interval(T,-Inf,Inf) : ratio-C(.1)]
                                end
                            elseif is_liu
                                # A predecessor step is diagnostic only, with no repair.
                                margins=interval_scope((C,T)->fill(C(1),prob.m),bits)
                            elseif alpha==1
                                # Identical unit-step arithmetic preserves E/R coincidence.
                                margins=interval_scope(bits) do C,T
                                    f(bits)+C(alpha)*(C(p.sigma)*Q.-delta)+nu(bits)-ft
                                end
                            else
                                margins=interval_scope(bits) do C,T
                                    (F(bits)+nu(bits)).+C(alpha)*C(p.sigma)*Q.-(ft+gt)
                                end
                            end
                        else
                            margins=interval_scope(bits) do C,T
                                f(bits)+C(alpha)*(C(p.sigma)*Q.-delta)+nu(bits)-ft
                            end
                        end
                    finally
                        seconds=max(0.0,(clock()-tf)/1e9-(ledger.extra_refine_seconds-extra0))
                        time_trials+=seconds
                        trial_f_seconds+=max(0.0,seconds-(trial_g_seconds-g_seconds_before))
                        if is_comparator
                            trial_row[:time_f]=trial_f_seconds
                            trial_row[:time_g]=trial_g_seconds
                        end
                    end
                    # A coarse enclosure can overflow while still containing
                    # the true margin. Re-evaluate the same trial/direction at
                    # the next permitted precision before storing finite bounds.
                    any(b->!isfinite(_lower(b)) || !isfinite(_upper(b)),margins) && continue
                    margin_bounds=[_bounds(b) for b in margins]
                    trial_row[:margin_bounds]=margin_bounds
                    if is_tr && ratio_state==:unresolved
                        continue
                    elseif all(b->b[1]>=0,margin_bounds)
                        state=:accepted; trial_f=ft; decision=true; ellaccepted=ell; break
                    elseif any(b->b[2]<0,margin_bounds)
                        state=:rejected
                        _count!(ledger,:f_evals_rejected,trial_f_evals)
                        break
                    end
                end
                trial_row[:status]=state
                trial_row[:elapsed]=(time_ns()-pop!(trial_row,:_started_ns))/1e9
                if is_comparator
                    trial_row[:time_f]=trial_f_seconds; trial_row[:time_g]=trial_g_seconds
                    if state==:accepted
                        _count!(ledger,:f_evals_accepted,trial_f_evals)
                        _count!(ledger,:g_evals_accepted_trials,trial_g_evals)
                        time_accepted_f+=trial_f_seconds; time_accepted_g+=trial_g_seconds
                    elseif state==:rejected
                        _count!(ledger,:g_evals_rejected_trials,trial_g_evals)
                        _count!(ledger,:g_evals_at_rejected_trials,trial_g_evals)
                        is_r && _count!(ledger,:r_trial_g_evals,trial_g_evals)
                        time_rejected_f+=trial_f_seconds; time_rejected_g+=trial_g_seconds
                    end
                end
                decision && break
                state==:unresolved && return finish(:unresolved_decision)
            end
            if is_tr
                tr_sigma_next=ratio_state==:expanded ?
                    max(COMPARATOR_DEFAULTS.tr_minimum,COMPARATOR_DEFAULTS.tr_decrease*tr_sigma) :
                    ratio_state==:accepted ? tr_sigma : COMPARATOR_DEFAULTS.tr_increase*tr_sigma
                push!(tr_ratios,Dict(:k=>k,:attempt=>attempt,:sigma=>tr_sigma,
                    :sigma_next=>tr_sigma_next,:lower=>ratio_bounds[1],:upper=>ratio_bounds[2],
                    :accepted=>decision,:status=>ratio_state,:value_lower=>native.value_lower,
                    :value_upper=>native.upper))
                push!(sigma_history,tr_sigma_next)
            end
            if !decision && (is_p || is_tr)
                native_row[:rejected]=true
                for event in native.trace
                    event[:rejected]=true
                end
                _count!(ledger,is_p ? :p_rejected_models : :tr_unsuccessful)
                attempt+=1
                if is_p
                    beta*=p.gamma
                else
                    tr_sigma=tr_sigma_next; beta=inv(tr_sigma)
                end
                continue
            end
            decision || return finish(:fail_linesearch)
            timedout() && return finish(:fail_time)
            tc=clock(); extra0=ledger.extra_refine_seconds
            xnext=point
            fnext=Fnext=delta=canonical_c=ab=nu_next=nothing
            cc=av=nn=eta=slack=fv=fnv=diagnostics=Lhat=model_data=nothing
            chord=nothing
            next_window=Function[]; control_bits=53; newcount=accepted+1; valid=false
            step_nonmonotone=false
            try
                check_phase!(:control_build)
                fnext=cache_oracle(let point=xnext
                    b->interval_values(prob,point,b;ledger)
                end)
                Fnext=cache_oracle(let point=xnext
                    b->interval_values(prob,point,b;ledger,include_g=true,phase=:accepted)
                end)
                delta=cache_oracle(let r=native
                    b->model_values(r,b)[2]
                end)
                canonical_c=cache_oracle(let fn=fnext,fb=f,oldnu=nu,dd=delta,aa=alpha
                    b->interval_scope(b) do C,T
                        oldnu(b)-(fn(b)-fb(b))-C(aa)*dd(b)
                    end
                end)
                if prob.polytopes===nothing
                    gb=_exact_penalty_values(prob.penalty,x.z;ledger,phase=:model_base)
                    ge=_exact_penalty_values(prob.penalty,_exact_rational.(x.z)+_exact_rational.(v.w);
                        ledger,phase=:model_endpoint)
                    gn=_exact_penalty_values(prob.penalty,xnext.z;ledger,phase=:accepted)
                    chord=_exact_rational(alpha).*(ge-gb)-(gn-gb)
                    any(<(0),chord) && throw(ModelBudgetError(:control_violation,"negative convexity chord"))
                else
                    chord=cache_oracle(let base=copy(x.z),endpoint=_exact_rational.(x.z)+
                            _exact_rational.(v.w),accepted_z=copy(xnext.z),aa=alpha
                        b->interval_scope(b) do C,T
                            gb=_support_values(prob,base,b;ledger,phase=:model_base)
                            ge=_support_values(prob,endpoint,b;ledger,phase=:model_endpoint)
                            gn=_support_values(prob,accepted_z,b;ledger,phase=:accepted)
                            [_nonnegative_interval(C(aa)*(ge[i]-gb[i])-(gn[i]-gb[i])) for i in 1:prob.m]
                        end
                    end)
                end
                ab=cache_oracle(let fb=F,fn=Fnext,oldnu=nu,cc=canonical_c,ch=chord
                    b->interval_scope(b) do C,T
                        raw=fb(b)-fn(b)+oldnu(b)
                        cv=ch isa Function ? ch(b) : C.(ch)
                        [_intersection(raw[i],cc(b)[i]+cv[i]) for i in 1:prob.m]
                    end
                end)
                next_window=vcat(window,Function[Fnext])
                length(next_window)>p.memory+1 && popfirst!(next_window)
                eta_oracle=nothing; nu_next=nothing
                if p.control==:N0
                    nu_next=_zero_reference(prob.m;checkpoint=()->_check_budget(ledger))
                    eta_oracle=b->interval_scope((C,T)->C(1),b)
                elseif p.control==:N1
                    nu_next=cache_oracle(let cc=canonical_c
                        b->interval_scope((C,T)->(C(1)-C(p.eta))*cc(b),b)
                    end)
                    eta_oracle=b->interval_scope((C,T)->C(p.eta),b)
                elseif p.control==:N2
                    next_R=cache_oracle(let win=next_window
                        b->[_interval_max([ff(b)[i] for ff in win]) for i in 1:prob.m]
                    end)
                    old_R=cache_oracle(let win=window
                        b->[_interval_max([ff(b)[i] for ff in win]) for i in 1:prob.m]
                    end)
                    nu_next=cache_oracle(let win=next_window,ff=Fnext
                        b->interval_scope(b) do C,T
                            [_interval_max(vcat([C(0)],[ww(b)[i]-ff(b)[i]
                                for ww in win if ww!==ff])) for i in 1:prob.m]
                        end
                    end)
                    eta_oracle=let aa=ab,old=old_R,new=next_R
                        b->interval_scope(b) do C,T
                            _intersection(_interval_min((old(b)-new(b))./aa(b)),
                                IA.interval(T,0,1))
                        end
                    end
                else
                    Qnew=1+_exact_rational(p.theta)*Qref
                    next_C=cache_oracle(let old=Cref,fn=Fnext,qq=Qnew
                        b->interval_scope((C,T)->(C(1)-C(inv(qq)))*old(b)+C(inv(qq))*fn(b),b)
                    end)
                    nu_next=cache_oracle(let aa=ab,qq=Qnew
                        b->interval_scope((C,T)->(C(1)-C(inv(qq)))*aa(b),b)
                    end)
                    eta_oracle=let qq=Qnew
                        b->interval_scope((C,T)->C(inv(qq)),b)
                    end
                    Cref=next_C; Qref=Qnew
                end
                control_bits=53; cc=av=nn=eta=slack=nothing; control_state=:unresolved_decision
                for bits in (53,128,256,512,1024)
                    bits>p.max_precision && break
                    control_bits=bits
                    check_phase!(:control_c)
                    cc=canonical_c(bits)
                    !is_r && !is_liu && any(_upper(t)<0 for t in cc) &&
                        throw(ModelBudgetError(:control_violation,"negative control quantity"))
                    (is_r || is_liu || all(_lower(t)>0 for t in cc)) || continue
                    check_phase!(:control_a)
                    av=ab(bits)
                    check_phase!(:control_nu)
                    nn=nu_next(bits)
                    check_phase!(:control_eta)
                    eta=eta_oracle(bits)
                    check_phase!(:control_admissibility)
                    control_state,slack=interval_scope(bits) do C,T
                        ratios=p.control==:N2 ? (old_R(bits)-next_R(bits))./ab(bits) : nothing
                        cv=chord isa Function ? chord(bits) : chord
                        is_liu ? (:valid,fill(C(0),prob.m)) :
                            _control_certificate(p.control,cc,av,nn,eta,cv;ratios,full_objective=is_r)
                    end
                    control_state==:unresolved_decision || break
                end
                control_state==:valid || throw(ModelBudgetError(control_state,
                    "control admissibility unresolved or violated"))
                valid=true
                check_phase!(:control_diagnostics)
                fv=F(control_bits); fnv=Fnext(control_bits)
                step_nonmonotone=any(_lower(fnv[i]-fv[i])>0 for i in 1:prob.m)
                is_liu && step_nonmonotone && _count!(ledger,:liu_objective_increases)
                newcount=accepted+1
                diagnostics=step_diagnostics(prob,x,v,alpha;bits=control_bits,ledger)
                model_data=model_cache===nothing ? interval_model_data(prob,x,beta,control_bits;ledger) :
                    model_cache(beta,control_bits)
                Lhat=interval_scope(control_bits) do C,T
                    denom=C(alpha)^2*(sum(C(t)^2 for t in v.xi)+sum(C(t)^2 for t in v.w))
                    [ _bounds(C(2)*(fnext(control_bits)[i]-f(control_bits)[i]-
                        C(alpha)*(_dot(model_data.G[:,i],C.(v.xi))+_dot(model_data.h[:,i],C.(v.w))))/denom)
                      for i in 1:prob.m ]
                end
                check_phase!(:control_diagnostics_done)
            finally
                time_controls+=max(0.0,(clock()-tc)/1e9-(ledger.extra_refine_seconds-extra0))
            end
            beta_next=beta; beta_info=Dict{Symbol,Any}()
            is_p && p.beta_rule==:fixed && (beta_next=1.0)
            is_tr && (beta_next=inv(tr_sigma_next))
            if p.beta_rule!=:fixed
                check_phase!(:beta_update)
                tb=clock()
                try
                    if p.beta_rule==:last_step
                        beta_next=_last_step_beta(beta,alpha,p.gamma,p.beta_min,p.beta_max)
                        beta_info[:beta_reason]=alpha==1 ? :last_step_growth : :last_step_reduction
                        raw=alpha==1 ? beta/p.gamma : alpha*beta
                        beta_info[:beta_clipped]=beta_next!=raw
                    else
                        beta_next,beta_info=_spectral_beta(p,beta,prob,x,xnext,native.omega,model_data,ledger)
                        is_p && ((beta_next,beta_info)=_comparator_initial_beta(p,beta_next,beta_info))
                    end
                    merge!(beta_info,_adaptive_flat_trace(x,xnext,v))
                    check_phase!(:beta_update_done)
                finally
                    time_beta+=(clock()-tb)/1e9
                end
            end
            pending_record=nothing
            if track
                values=merge(diagnostics,Dict{Symbol,Any}(:accepted=>true,:status=>:accepted,
                    :beta=>beta,:beta_next=>beta_next,:beta_rule=>p.beta_rule,
                    :alpha=>alpha,:alpha_initial=>alpha0,:ell=>ellaccepted,
                    :theta_lower=>native.lower,:theta_upper=>native.upper,
                    :vnorm=>normv,:vnorm_bounds=>native_norm_bounds,:F=>[_bounds(t) for t in fv],
                    :nu=>[_bounds(t) for t in nu(control_bits)],:a=>[_bounds(t) for t in av],
                    :c=>[_bounds(t) for t in cc],:eta=>_bounds(eta),
                    :nu_next=>[_bounds(t) for t in nn],:control_valid=>valid,
                    :admissibility_slack=>[_bounds(t) for t in slack],
                    :g_chord=>chord isa Function ? [_bounds(t) for t in chord(control_bits)] : chord,
                    :control_identity=>p.control,:control_precision=>control_bits,
                    :Lhat=>Lhat,:counters=>copy(ledger.counts)))
                if p.beta_rule!=:fixed
                    merge!(values,beta_info)
                    values[:omega]=copy(native.omega)
                end
                if is_comparator
                    values[:omega]=copy(native.omega)
                    values[:native_direction]=Dict(:xi=>copy(v.xi),:w=>copy(v.w))
                    values[:attempt]=attempt
                    if is_tr
                        values[:tr_ratio]=ratio_bounds; values[:tr_sigma]=tr_sigma
                        values[:tr_sigma_next]=tr_sigma_next
                    elseif is_liu
                        values[:liu_objective_increase]=step_nonmonotone
                    end
                end
                pending_record=IterRecord(k,ledger.counts[:f_evals_scalar],elapsed()-time_assess,values)
            end
            check_phase!(:control_commit)
            pending_record!==nothing && push!(history,pending_record)
            if is_comparator
                native_row[:accepted]=true
                for event in native.trace
                    event[:accepted]=true
                end
            end
            accepted=newcount; x=xnext; F=Fnext; f=fnext; nu=nu_next; window=next_window
            is_comparator && push!(accepted_betas,beta)
            (is_p || is_tr || is_liu) && (model_cache=_comparator_model_cache(prob,x,ledger))
            is_tr && (tr_sigma=tr_sigma_next)
            attempt=0
            beta=beta_next
            nonmonotone+=step_nonmonotone
            timedout() && return finish(:fail_time)
            previous=alpha
            callback!==nothing && callback(k,current_reference ?
                Float64(_negate_bound(lastref.lower)) : NaN,p.maxiter)
        end
    catch err
        err isa InterruptException && rethrow()
        err isa ModelBudgetError && return finish(err.status;reason=err.reason)
        return finish(:numerical_error;reason=sprint(showerror,err))
    end
    finish(:fail_maxit)
end
