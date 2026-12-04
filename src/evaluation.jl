"""Actual oracle calls, phase labels and cached-value ownership are recorded separately."""
Base.@kwdef mutable struct EvalLedger
    maximum_precision_used::Int=0
    counts::Dict{Symbol,Int}=Dict(k=>0 for k in
        (:f_evals_scalar,:f_evals_rejected,:grad_evals,:g_evals,:g_lp_solves,
         :g_evals_at_rejected_trials,:exp_calls,:log_calls,:model_solves,
         :model_calls,:assessment_solves,:certificate_continuations,
         :precision_escalations,:curvature_evals,:g_requests,:g_cache_hits,
         :support_native_errors,:support_candidate_fallbacks))
    penalty_hook::Any=nothing
    certify_seconds::Float64=0.0
    certify_depth::Int=0
    certify_started_ns::UInt64=UInt64(0)
    timer_clock_ns::Any=time_ns
    extra_refine_seconds::Float64=0.0
    g_cache::Dict{Any,Vector{Rational{BigInt}}}=Dict{Any,Vector{Rational{BigInt}}}()
    call_limit::Int=typemax(Int)
    budget_check::Any=nothing
    model_context::Dict{Symbol,Any}=Dict{Symbol,Any}()
    model_events::Vector{Dict{Symbol,Any}}=Dict{Symbol,Any}[]
    support_cache::Dict{Any,Any}=Dict{Any,Any}()
    support_states::IdDict{Any,Any}=IdDict{Any,Any}()
    support_events::Vector{Dict{Symbol,Any}}=Dict{Symbol,Any}[]
    support_highs_run_fn::Any=nothing
    support_gap::Float64=1e-10
    support_max_precision::Int=1024
    inner_deadline_ns::UInt64=typemax(UInt64)
    support_seconds::Float64=0.0
    penalty_seconds::Float64=0.0
    oracle_trace::Union{Nothing,Vector{Dict{Symbol,Any}}}=nothing
    oracle_log_dir::Union{Nothing,String}=nothing
    deadline_clock_ns::Any=time_ns
    deadline_run::Union{Nothing,Dict{Symbol,Any}}=nothing
    deadline_model::Union{Nothing,Dict{Symbol,Any}}=nothing
    deadline_model_cap::Union{Nothing,Float64}=nothing
    deadline_model_prefix::Float64=0.0
    deadline_overruns::Dict{Tuple{Symbol,Symbol,Symbol},Dict{Symbol,Any}}=Dict{Tuple{Symbol,Symbol,Symbol},Dict{Symbol,Any}}()
    deadline_maxima::Dict{Symbol,Dict{Symbol,Any}}=Dict{Symbol,Dict{Symbol,Any}}()
end

# These observers never check a budget or change a numerical clock/deadline.
# A model state is retained by its certificate so later refinements resume the
# same cumulative charge, excluding time spent on unrelated outer work.
_deadline_clock_origin(clock,started)=clock===time_ns ? UInt64(started) : nothing
function _begin_deadline_run!(ledger::EvalLedger,cap;model_cap_seconds=nothing,started_ns=nothing,
        observe_stages=true,clock_scope=:monotonic_wall)
    ledger.deadline_run=Dict(:cap_seconds=>Float64(cap),
        :started_ns=>UInt64(started_ns===nothing ? ledger.deadline_clock_ns() : started_ns),
        :observe_stages=>observe_stages,:clock_scope=>clock_scope)
    ledger.deadline_model_cap=model_cap_seconds===nothing ? nothing : Float64(model_cap_seconds)
    nothing
end
_begin_deadline_model!(::Nothing,allocation;kwargs...)=(;owned=false,state=nothing)
function _begin_deadline_model!(ledger::EvalLedger,allocation;state=nothing,
        prefix_seconds=ledger.deadline_model_prefix,started_ns=nothing)
    ledger.deadline_model!==nothing && return (;owned=false,state=ledger.deadline_model[:state])
    if state===nothing
        cap=ledger.deadline_model_cap===nothing ? Float64(allocation) : ledger.deadline_model_cap
        state=Dict{Symbol,Any}(:cap_seconds=>cap,:allocated_seconds=>Float64(allocation),
            :elapsed_seconds=>Float64(prefix_seconds),:context=>copy(ledger.model_context))
    end
    origin=started_ns===nothing ? ledger.deadline_clock_ns() : started_ns
    ledger.deadline_model=Dict(:state=>state,:started_ns=>UInt64(origin),
        :elapsed_before=>state[:elapsed_seconds])
    (;owned=true,state)
end
function _deadline_unavailable(cap,reason;seconds=nothing)
    Dict{Symbol,Any}(:cap=>cap,:available=>false,:availability_reason=>reason,
        :cap_seconds=>seconds isa Real && isfinite(seconds) ? seconds : nothing,
        :elapsed_seconds=>nothing,:excess_seconds=>nothing,
        :allocated_seconds=>nothing,:backend=>nothing,:step=>nothing,:precision=>nothing)
end
function _retain_deadline!(ledger,row)
    cap=row[:cap];key=(cap,row[:backend],row[:step])
    previous=get(ledger.deadline_overruns,key,nothing)
    # Ties prefer the earlier real observation, including nested native scopes.
    better(old)=old===nothing || row[:excess_seconds]>old[:excess_seconds] ||
        (row[:excess_seconds]==old[:excess_seconds] && row[:elapsed_seconds]>old[:elapsed_seconds])
    better(previous) && (ledger.deadline_overruns[key]=row)
    better(get(ledger.deadline_maxima,cap,nothing)) && (ledger.deadline_maxima[cap]=row)
    nothing
end
function _observe_deadline!(ledger::EvalLedger;backend=:host,step=:checkpoint,precision=nothing,
        kind=:host,status=:complete,include_run=true,include_model=true,now_ns=nothing,force_run=false)
    ledger.deadline_run===nothing && ledger.deadline_model===nothing && return nothing
    now=UInt64(now_ns===nothing ? ledger.deadline_clock_ns() : now_ns)
    contexts=Tuple{Symbol,Float64,Float64,Any,Any}[]
    if include_run && ledger.deadline_run!==nothing &&
            (force_run || ledger.deadline_run[:observe_stages])
        run=ledger.deadline_run
        context=ledger.deadline_model===nothing ? ledger.model_context : ledger.deadline_model[:state][:context]
        push!(contexts,(:run,run[:cap_seconds],(now-run[:started_ns])/1e9,nothing,context))
    end
    if include_model && ledger.deadline_model!==nothing
        model=ledger.deadline_model;state=model[:state]
        elapsed=model[:elapsed_before]+(now-model[:started_ns])/1e9
        push!(contexts,(:model,state[:cap_seconds],elapsed,state[:allocated_seconds],state[:context]))
    end
    for (cap,seconds,elapsed,allocation,context) in contexts
        isfinite(seconds) || continue
        row=Dict{Symbol,Any}(:cap=>cap,:cap_seconds=>seconds,:elapsed_seconds=>elapsed,
            :excess_seconds=>max(0.0,elapsed-seconds),:allocated_seconds=>allocation,
            :backend=>backend,:step=>step,:precision=>precision,:oracle_kind=>kind,
            :clock_scope=>cap==:run ? ledger.deadline_run[:clock_scope] : :monotonic_wall,
            :status=>status,:available=>true,:availability_reason=>nothing,
            :model_context=>copy(context))
        for key in (:k,:phase,:beta,:problem_id,:attempt)
            haskey(context,key) && (row[key==:phase ? :model_phase : key]=context[key])
        end
        _retain_deadline!(ledger,row)
    end
    nothing
end
_end_deadline_model!(::Nothing,scope)=nothing
function _end_deadline_model!(ledger::EvalLedger,scope)
    scope.owned || return nothing
    _observe_deadline!(ledger;step=:model_finish,include_run=false)
    active=ledger.deadline_model
    scope.state[:elapsed_seconds]=active[:elapsed_before]+
        (UInt64(ledger.deadline_clock_ns())-active[:started_ns])/1e9
    ledger.deadline_model=nothing
    nothing
end
function _deadline_metrics(ledger::EvalLedger;checkpoint=:finish,now_ns=nothing)
    _observe_deadline!(ledger;step=checkpoint,include_model=false,now_ns,force_run=true)
    maxima=Dict{Symbol,Any}()
    for cap in (:model,:run)
        seconds=cap==:model ? ledger.deadline_model_cap :
            ledger.deadline_run===nothing ? nothing : ledger.deadline_run[:cap_seconds]
        reason=seconds!==nothing && !isfinite(seconds) ? "cap disabled" : "no observed $(cap) scope"
        maxima[cap]=get(ledger.deadline_maxima,cap,_deadline_unavailable(cap,reason;seconds))
    end
    Dict{Symbol,Any}(:deadline_evidence_version=>1,:deadline_maxima=>maxima,
        :deadline_overruns=>[copy(ledger.deadline_overruns[key]) for key in
            sort!(collect(keys(ledger.deadline_overruns));by=string)])
end
_count!(::Nothing,key,n=1)=nothing
_observe_precision!(::Nothing,bits)=nothing
_observe_precision!(ledger::EvalLedger,bits)=(ledger.maximum_precision_used=max(ledger.maximum_precision_used,Int(bits)))
_count!(c::EvalLedger,key,n=1)=(c.counts[key]=get(c.counts,key,0)+n)

struct ModelBudgetError <: Exception
    status::Symbol
    reason::String
end
Base.showerror(io::IO,e::ModelBudgetError)=print(io,e.reason)
function _check_budget(ledger)
    ledger!==nothing && ledger.budget_check!==nothing && ledger.budget_check()
    nothing
end

"""Enter a certificate scope; nested verification is measured by its outer scope."""
_begin_certificate_timing!(::Nothing)=nothing
function _begin_certificate_timing!(ledger::EvalLedger)
    if ledger.certify_depth==0
        ledger.certify_started_ns=UInt64(ledger.timer_clock_ns())
    end
    ledger.certify_depth+=1
    return nothing
end

_end_certificate_timing!(::Nothing)=nothing
function _end_certificate_timing!(ledger::EvalLedger)
    ledger.certify_depth>0 || throw(ArgumentError("no certificate timing scope is active"))
    ledger.certify_depth-=1
    if ledger.certify_depth==0
        ledger.certify_seconds+=(UInt64(ledger.timer_clock_ns())-ledger.certify_started_ns)/1e9
        ledger.certify_started_ns=UInt64(0)
    end
    return nothing
end

_certificate_seconds_at(::Nothing,now_ns)=0.0
function _certificate_seconds_at(ledger::EvalLedger,now_ns)
    ledger.certify_seconds+(ledger.certify_depth==0 ? 0.0 :
        (UInt64(now_ns)-ledger.certify_started_ns)/1e9)
end

function _begin_model_call!(ledger;event=:generator,bits=53,context=nothing)
    _check_budget(ledger)
    if ledger!==nothing && ledger.counts[:model_calls]>=ledger.call_limit
        throw(ModelBudgetError(:fail_maxsolves,"model invocation cap"))
    end
    # Model invocations are sequential. Some callers defer cleanup until a
    # subsequent invocation; close that interval before taking a new snapshot.
    ledger!==nothing && !isempty(ledger.model_events) &&
        _finalize_model_event!(last(ledger.model_events))
    _count!(ledger,:model_calls)
    if event==:generator && ledger!==nothing
        phase=get(ledger.model_context,:phase,:native)
        _count!(ledger,phase==:assessment ? :assessment_solves : :model_solves)
    end
    row=Dict{Symbol,Any}(:event=>event,:precision=>bits,:status=>:started,:inner_iters=>0)
    if ledger!==nothing
        merge!(row,context===nothing ? ledger.model_context : context)
        row[:call_id]=ledger.counts[:model_calls]
        push!(ledger.model_events,row)
    end
    began=UInt64(ledger===nothing ? time_ns() : ledger.timer_clock_ns())
    row[:_started_ns]=began
    row[:_timing_ledger]=ledger
    row[:_certify_before]=_certificate_seconds_at(ledger,began)
    row
end
function _finalize_model_event!(row)
    ledger=pop!(row,:_timing_ledger,nothing)
    cert_before=pop!(row,:_certify_before,0.0)
    if haskey(row,:_started_ns)
        began=pop!(row,:_started_ns)
        ended=UInt64(ledger===nothing ? time_ns() : ledger.timer_clock_ns())
        get!(row,:elapsed,(ended-began)/1e9)
        row[:certify_seconds]=max(0.0,_certificate_seconds_at(ledger,ended)-cert_before)
        row[:status]==:started && (row[:status]=:failed)
    end
    get!(row,:certify_seconds,0.0)
    row
end
function _model_iteration_total(events)
    counts=[get(event,:inner_iters,0) for event in events]
    any(isnothing,counts) ? nothing : sum(counts;init=0)
end

"""Exact l1 values cached by the complete weights and dyadic/rational point."""
function _exact_penalty_values(weights,z;ledger=nothing,phase=:model)
    wz=_exact_rational.(weights); zz=_exact_rational.(z); m=size(wz,2)
    key=(size(wz),Tuple(wz),Tuple(zz))
    _count!(ledger,:g_requests,m)
    if ledger!==nothing && haskey(ledger.g_cache,key)
        _count!(ledger,:g_cache_hits,m)
        return ledger.g_cache[key]
    end
    _count!(ledger,:g_evals,m)
    phase==:trial && _count!(ledger,:g_evals_at_rejected_trials,m)
    began=time_ns()
    try
        ledger!==nothing && ledger.penalty_hook!==nothing && ledger.penalty_hook(phase,z)
        values=[sum(wz[j,i]*abs(zz[j]) for j in eachindex(zz)) for i in 1:m]
        ledger!==nothing && (ledger.g_cache[key]=values)
        values
    finally
        ledger!==nothing && (ledger.penalty_seconds+=(time_ns()-began)/1e9)
    end
end

function _signed_power(z,p)
    _lower(z)>=0 && return z^p
    _upper(z)<=0 && return -((-z)^p)
    T=typeof(IA.inf(z))
    lo=IA.interval(T,-IA.inf(z)); hi=IA.interval(T,IA.sup(z))
    IA.interval(T,-IA.sup(lo^p),IA.sup(hi^p))
end
function _smooth_values(prob,s,z,C)
    vals=[zero(C(0)) for _ in 1:prob.m]
    for i in 1:prob.m
        for l in 1:prob.d+1
            r=hyperbolic_distance(s,C.(prob.anchors[i][:,l]))
            loss=prob.loss==:squared ? r^2/C(2) :
                C(prob.cauchy_c)*log1p(r^2/C(prob.cauchy_c))
            vals[i]+=C(prob.kappa[l,i])*loss
        end
        vals[i]+=C(prob.rho[i])*sum((z[j]-C(prob.centers[j,i]))^2 for j in 1:prob.q)/C(2)
        if prob.power!==nothing
            vals[i]+=C(prob.power_a)/C(prob.power)*abs(z[1])^C(prob.power)+C(prob.linear_s)*z[1]
        end
    end
    vals
end
function _smooth_gradients(prob,s,z,C)
    B=hyperbolic_frame(s)
    G=fill(zero(C(0)),prob.d,prob.m); h=fill(zero(C(0)),prob.q,prob.m)
    for i in 1:prob.m
        for l in 1:prob.d+1
            a=C.(prob.anchors[i][:,l]); logv=hyperbolic_log(s,a)
            factor=prob.loss==:squared ? C(1) :
                C(2)/(C(1)+hyperbolic_distance(s,a)^2/C(prob.cauchy_c))
            for j in 1:prob.d
                coeff=sum(B[t,j]*logv[t] for t in 1:prob.d)-B[end,j]*logv[end]
                G[j,i]-=C(prob.kappa[l,i])*factor*coeff
            end
        end
        for j in 1:prob.q
            h[j,i]=C(prob.rho[i])*(z[j]-C(prob.centers[j,i]))
        end
        if prob.power!==nothing
            h[1,i]+=C(prob.power_a)*_signed_power(z[1],C(prob.power)-C(1))+C(prob.linear_s)
        end
    end
    G,h
end
function smooth_values(prob::P2Problem,x::ProductPoint; ledger=nothing)
    _count!(ledger,:f_evals_scalar,prob.m)
    T=promote_type(eltype(x.s),eltype(x.z))
    _smooth_values(prob,T.(x.s),T.(x.z),T)
end
function smooth_gradients(prob::P2Problem,x::ProductPoint; ledger=nothing)
    _count!(ledger,:grad_evals,prob.m)
    _count!(ledger,:log_calls,prob.m*(prob.d+1))
    T=promote_type(eltype(x.s),eltype(x.z))
    _smooth_gradients(prob,T.(x.s),T.(x.z),T)
end
function _g_values(prob,z,C; ledger=nothing,phase=:model)
    prob.polytopes===nothing && return C.(_exact_penalty_values(prob.penalty,z;ledger,phase))
    bits=precision(_lower(C(0)))
    _support_values(prob,z,bits;ledger,phase)
end
function interval_values(prob,x,bits; ledger=nothing,include_g=false,phase=:base)
    _observe_precision!(ledger,bits)
    interval_scope(bits) do C,T
        _count!(ledger,:f_evals_scalar,prob.m)
        f=_smooth_values(prob,C.(x.s),C.(x.z),C)
        include_g ? f+_g_values(prob,x.z,C;ledger,phase) : f
    end
end
function interval_model_data(prob,x,beta,bits; ledger=nothing)
    _observe_precision!(ledger,bits)
    interval_scope(bits) do C,T
        _count!(ledger,:grad_evals,prob.m)
        _count!(ledger,:log_calls,prob.m*(prob.d+1))
        G,h=_smooth_gradients(prob,C.(x.s),C.(x.z),C)
        if prob.polytopes===nothing
            L1Model(G,h,C.(prob.penalty),C.(x.z),C(beta);
                exact_z=_exact_rational.(x.z),exact_penalty=_exact_rational.(prob.penalty))
        else
            RobustModel(G,h,C.(x.z),C(beta),prob.polytopes;exact_z=_exact_rational.(x.z))
        end
    end
end

function _directional_curvature(prob,s,z,xi,w,C;ledger=nothing)
    n2=_sq(xi); B=hyperbolic_frame(s)
    out=Any[]
    for i in 1:prob.m
        total=C(prob.rho[i])*_sq(w)
        for l in 1:prob.d+1
            a=C.(prob.anchors[i][:,l]); r=hyperbolic_distance(s,a)
            if _iszero(r)
                total+=C(prob.kappa[l,i])*(prob.loss==:squared ? C(1) : C(2))*n2
                continue
            end
            _count!(ledger,:log_calls)
            logv=hyperbolic_log(s,a)
            u=[_dot(view(B,j,:),xi) for j in axes(B,1)]
            pairing=sum(logv[j]*u[j] for j in 1:prob.d)-logv[end]*u[end]
            if _lower(r)<=0
                # Radial projection is bounded by the direction norm.
                proj=IA.interval(typeof(IA.inf(r)),0,IA.sup(n2))
                rcoth=C(1)+r^2
            else
                proj=pairing^2/r^2
                rcoth=r/tanh(r)
            end
            rad=prob.loss==:squared ? C(1) :
                C(2)*(C(1)-r^2/C(prob.cauchy_c))/(C(1)+r^2/C(prob.cauchy_c))^2
            trans=prob.loss==:squared ? rcoth :
                C(2)*rcoth/(C(1)+r^2/C(prob.cauchy_c))
            total+=C(prob.kappa[l,i])*(trans*n2+(rad-trans)*proj)
        end
        if prob.power!==nothing && !_iszero(w[1])
            if _lower(abs(z[1]))<=0
                push!(out,nothing); continue
            end
            total+=C(prob.power_a)*(C(prob.power)-C(1))*
                abs(z[1])^(C(prob.power)-C(2))*w[1]^2
        end
        push!(out,_bounds(total))
    end
    out
end
function step_diagnostics(prob,x,v,alpha;bits=128,ledger=nothing)
    interval_scope(bits) do C,T
        s=C.(x.s); z=C.(x.z); xi=C.(v.xi); w=C.(v.w)
        ys=hyperbolic_point(s); B=hyperbolic_frame(s)
        u=[_dot(view(B,j,:),xi) for j in axes(B,1)]
        r=sqrt(_sq(xi))
        curvatures=Any[]
        for t in (0.0,alpha/2,alpha)
            _count!(ledger,:exp_calls)
            st=hyperbolic_exp(s,xi,C(t)); zt=z+C(t)*w
            ut=_iszero(r) ? u : r*sinh(C(t)*r)*ys+cosh(C(t)*r)*u
            Bt=hyperbolic_frame(st)
            xit=[sum(Bt[j,l]*ut[j] for j in 1:prob.d)-Bt[end,l]*ut[end] for l in 1:prob.d]
            push!(curvatures,_directional_curvature(prob,st,zt,xit,w,C;ledger))
        end
        _count!(ledger,:exp_calls)
        sn=hyperbolic_exp(s,xi,C(alpha))
        distances=[[_bounds(hyperbolic_distance(sn,C.(prob.anchors[i][:,l])))
            for l in 1:prob.d+1] for i in 1:prob.m]
        _count!(ledger,:curvature_evals,3prob.m)
        Dict{Symbol,Any}(:anchor_distances=>distances,:directional_curvature=>curvatures,
            :negative_curvature_observed=>any(c!==nothing && c[2]<0
                for row in curvatures for c in row),
            :w1=>v.w[1],
            :quadratic_estimate_failure_witness=>prob.power!==nothing &&
                iszero(x.z[1]) && !iszero(v.w[1]))
    end
end
