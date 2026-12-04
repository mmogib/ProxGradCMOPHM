"""Counts eligible for ratio reports, provided every successful value is positive."""
const EXPERIMENT_RATIO_COUNTS=("model_calls","model_solves","f_evals_scalar","grad_evals","g_evals")
const EXPERIMENT_AUDIT_COUNTS=("iterations",EXPERIMENT_RATIO_COUNTS...,"model_inner_iters",
    "f_evals_rejected","g_lp_solves","g_lp_refinements","g_evals_at_rejected_trials","exp_calls","log_calls",
    "assessment_solves","assessment_skips","certificate_continuations","precision_escalations",
    "curvature_evals","g_requests","g_cache_hits","beta_grad_evals","parallel_transport_calls",
    "native_attempts","assessment_reuses","smooth_gradient_reuses","p_rejected_models","tr_unsuccessful",
    "liu_objective_increases","f_evals_accepted","g_evals_accepted_trials","g_evals_rejected_trials",
    "r_trial_g_evals","coordinate_retries","coordinate_retry_accepts","fallback_solves","fallback_calls",
    "continuation_solves","continuation_calls","candidate_retries","candidate_retry_accepted")
const _EXPERIMENT_CLOCKS=("primary_seconds","inclusive_seconds","outer_seconds")
const _EXPERIMENT_BLOCKS=("main","extension","c1","robust","cauchy")
const _EXPERIMENT_EXPORT_ALIASES=Dict("group_id"=>"group_key","copy"=>"copy_index",
    "fallback_solves"=>"fallback_calls","continuation_solves"=>"continuation_calls",
    "max_precision"=>"maximum_precision","candidate_retries"=>"coordinate_retries",
    "candidate_retry_accepted"=>"coordinate_retry_accepts","rate_completion"=>"rate_outcome")

const _EXPERIMENT_OVERRUN_FIELDS=("cap","backend","step","oracle_kind","precision","status","clock_scope",
    "model_phase","problem_id","k","beta","attempt","model_context","cap_seconds",
    "allocated_seconds","elapsed_seconds","excess_seconds","available","availability_reason")
const _EXPERIMENT_OVERRUN_ID_FIELDS=("phase","task_key","run_id","attempt_id","session_id",
    "group_id","group_attempt_id","copy_index","replicate","block","instance_key","start_id","setting",
    "selection_scope","selected","attempt_state","group_state")

"""Bounded actual-copy deadline observations; absent evidence stays unavailable."""
function experiment_overrun_rows(row)
    identity=Dict{String,Any}(key=>_experiment_field(row,key) for key in _EXPERIMENT_OVERRUN_ID_FIELDS)
    identity["task_key"]=_experiment_key(row)
    identity["group_id"]=_experiment_field(row,"group_id",_experiment_field(row,"group_key"))
    records=_experiment_value(row,"deadline_overruns",Any[])
    (records===nothing || ismissing(records)) && (records=Any[])
    # Accept already extracted observations, which permits bounded streaming
    # reductions of per-database resource maxima without averaging copies.
    direct=_experiment_field(row,"cap")!==nothing
    direct && (records=[row])
    out=Dict{String,Any}[]
    for record in records
        fields=Dict{String,Any}(key=>_experiment_field(record,key) for key in _EXPERIMENT_OVERRUN_FIELDS)
        fields["cap"]=string(fields["cap"])
        for key in ("backend","step","oracle_kind","model_phase","status","clock_scope")
            fields[key]===nothing || (fields[key]=string(fields[key]))
        end
        # Summary reductions may carry the original winning copy explicitly.
        copy_index=_experiment_field(record,"copy_index")
        copy_index===nothing || (fields["copy_index"]=copy_index)
        push!(out,merge(identity,fields))
    end
    direct && return out
    supplied=_experiment_value(row,"deadline_maxima",Dict())
    for cap in ("model","run")
        any(r->r["cap"]==cap,out) && continue
        saved=_experiment_field(supplied,cap)
        reason=saved===nothing ? "deadline evidence unavailable in this record" :
            _experiment_field(saved,"availability_reason","no observed $cap scope")
        fields=Dict{String,Any}(key=>nothing for key in _EXPERIMENT_OVERRUN_FIELDS)
        merge!(fields,Dict("cap"=>cap,"available"=>false,"availability_reason"=>reason,
            "cap_seconds"=>_experiment_field(saved,"cap_seconds")))
        push!(out,merge(identity,fields))
    end
    out
end

function _experiment_overrun_retain!(winners,record)
    phase=string(record["phase"]);cap=string(record["cap"])
    scopes=Tuple[("phase",phase,cap,nothing,nothing)]
    record["available"]===true && push!(scopes,("backend_step",phase,cap,record["backend"],record["step"]))
    for key in scopes
        prior=get(winners,key,nothing)
        available=record["available"]===true && record["excess_seconds"] isa Real
        better=prior===nothing || (available && (prior["available"]!==true ||
            record["excess_seconds"]>prior["excess_seconds"] ||
            (record["excess_seconds"]==prior["excess_seconds"] &&
                record["elapsed_seconds"] isa Real && prior["elapsed_seconds"] isa Real &&
                record["elapsed_seconds"]>prior["elapsed_seconds"])))
        # Equal maxima retain the first actual observation in persisted order.
        better && (winners[key]=merge(record,Dict("scope"=>first(key))))
    end
    nothing
end

"""Phase/cap maxima and backend/step maxima, with the winning actual-copy provenance."""
function experiment_overrun_maxima(rows)
    winners=Dict{Tuple,Dict{String,Any}}()
    for row in rows,record in experiment_overrun_rows(row)
        _experiment_overrun_retain!(winners,record)
    end
    [winners[key] for key in sort!(collect(keys(winners));by=string)]
end

function _experiment_field(row,key,default=nothing)
    if row isa AbstractDict
        haskey(row,string(key)) && return row[string(key)]
        haskey(row,Symbol(key)) && return row[Symbol(key)]
    elseif hasproperty(row,Symbol(key))
        return getproperty(row,Symbol(key))
    end
    instance=if row isa AbstractDict
        get(row,"instance",get(row,:instance,nothing))
    elseif hasproperty(row,:instance)
        getproperty(row,:instance)
    else
        nothing
    end
    if instance!==nothing && string(key)!="instance"
        return _experiment_field(instance,key,default)
    end
    nested=if row isa AbstractDict
        get(row,"values",get(row,:values,nothing))
    elseif hasproperty(row,:values)
        getproperty(row,:values)
    else
        nothing
    end
    nested===nothing || string(key)=="values" ? default : _experiment_field(nested,key,default)
end

function _experiment_value(row,key,default=nothing)
    value=_experiment_field(row,key)
    value===nothing || ismissing(value) || return value
    metrics=_experiment_field(row,"metrics")
    metrics===nothing ? default : _experiment_field(metrics,key,default)
end

_experiment_success(status)=string(status)=="success"
_experiment_unavailable(status)=status===nothing || ismissing(status) ||
    lowercase(string(status)) in ("unavailable","n/a","na","not_applicable")
_experiment_slot(row)=(string(_experiment_field(row,"instance_key")),
    _experiment_field(row,"start_id"),string(_experiment_field(row,"setting")))
_experiment_input_slot(row)=_experiment_slot(row)[1:2]
_experiment_key(row)=_experiment_field(row,"task_key",_experiment_field(row,"key"))

function _experiment_positive(value,label)
    value isa Real && isfinite(value) && value>0 ||
        throw(ArgumentError("$label must be finite and positive"))
    Float64(value)
end

function _experiment_floor(floor)
    floor isa Real && isfinite(floor) && floor>=0 ||
        throw(ArgumentError("time floor must be finite and nonnegative"))
    Float64(floor)
end

"""
Compare three successful repeat times on a single clock. A win requires strict
separation and a ratio of medians at least 1.05. The optional timing floor
raises each repeat before both comparisons. Ratios are returned in both directions.
"""
function experiment_time_comparison(left,right;floor=0.0)
    length(left)==3 && length(right)==3 || throw(ArgumentError("exactly three repeats are required"))
    threshold=_experiment_floor(floor)
    l=[_experiment_positive(x,"repeat time") for x in left]
    r=[_experiment_positive(x,"repeat time") for x in right]
    affected=any(x->x<threshold,l) || any(x->x<threshold,r)
    l=max.(l,threshold); r=max.(r,threshold)
    lm,rm=median(l),median(r)
    ratio=rm/lm
    direction=maximum(l)<minimum(r) && ratio>=1.05 ? :left :
        maximum(r)<minimum(l) && inv(ratio)>=1.05 ? :right : :tie
    (;direction,left_median=lm,right_median=rm,right_over_left=ratio,
        left_over_right=inv(ratio),floor_affected=affected)
end

"""Return :ratio only for clocks or the five strictly positive successful counts."""
function experiment_metric_kind(metric,rows)
    name=string(metric)
    name in _EXPERIMENT_CLOCKS && return :ratio
    name in EXPERIMENT_RATIO_COUNTS || return :raw
    successful=filter(r->_experiment_success(_experiment_value(r,"status")),collect(rows))
    positive=all(successful) do row
        value=_experiment_value(row,name)
        value isa Real && isfinite(value) && value>0
    end
    positive ? :ratio : :raw
end

"""
One input's performance ratios. Failed eligible settings get Inf, including an
all-failed input; unavailable settings are excluded. `denominator` is one when
any setting is eligible. Only clocks and EXPERIMENT_RATIO_COUNTS admit ratios.
"""
function experiment_profile_ratios(costs,statuses;eligible=collect(keys(statuses)),
        metric="primary_seconds",floor=0.0)
    name=string(metric)
    name in (_EXPERIMENT_CLOCKS...,EXPERIMENT_RATIO_COUNTS...) ||
        throw(ArgumentError("$name is a raw paired-count metric"))
    threshold=name in _EXPERIMENT_CLOCKS ? _experiment_floor(floor) : 0.0
    methods=sort!(unique(string.(collect(eligible))))
    filter!(m->!_experiment_unavailable(_experiment_field(statuses,m)),methods)
    successful=filter(m->_experiment_success(_experiment_field(statuses,m)),methods)
    values=Dict(m=>max(_experiment_positive(_experiment_field(costs,m),"successful cost"),threshold)
        for m in successful)
    ratios=Dict{String,Float64}(m=>Inf for m in methods)
    if !isempty(successful)
        best=minimum(values[m] for m in successful)
        for method in successful
            ratios[method]=values[method]/best
        end
    end
    (;ratios,eligible=methods,successful,denominator=isempty(methods) ? 0 : 1,
        all_failed=!isempty(methods) && isempty(successful),
        floor_affected=threshold>0 && any(m->_experiment_field(costs,m)<threshold,successful))
end

"""
Reduce compact selected timing rows to one entry per input/start/setting.
Incomplete repeats, duplicate repeats, or a mixture of groups/sessions are
retained as invalid; they never produce a finite profile cost.
"""
function experiment_timing_summary(rows)
    grouped=Dict{Tuple,Vector{Any}}()
    for row in rows
        push!(get!(grouped,_experiment_slot(row),Any[]),row)
    end
    result=Dict{String,Any}[]
    for slot in sort!(collect(keys(grouped));by=string)
        members=grouped[slot]; firstrow=first(members)
        group_ids=unique(_experiment_field(r,"group_id",_experiment_field(r,"group_key")) for r in members)
        session_ids=unique(_experiment_field(r,"session_id",_experiment_field(r,"session")) for r in members)
        group_attempts=unique(_experiment_field(r,"group_attempt_id") for r in members)
        repeats=[_experiment_field(r,"replicate") for r in members]
        valid=length(members)==3 && Set(repeats)==Set(1:3) && length(group_ids)==1 &&
            length(session_ids)==1 && only(group_ids)!==nothing && only(session_ids)!==nothing
        valid=valid && !isempty(string(only(group_ids))) && !isempty(string(only(session_ids))) &&
            length(group_attempts)==1
        reason=valid ? nothing : "requires three distinct repeats in one selected group and session"
        success=valid && all(r->_experiment_success(_experiment_value(r,"status")),members)
        summary=Dict{String,Any}("instance_key"=>slot[1],"start_id"=>slot[2],"setting"=>slot[3],
            "block"=>_experiment_field(firstrow,"block"),"valid"=>valid,"reason"=>reason,
            "status"=>success ? "success" : valid && all(r->_experiment_unavailable(_experiment_value(r,"status")),members) ?
                "unavailable" : valid ? "failed_repeat" : "incomplete_group",
            "group_id"=>length(group_ids)==1 ? only(group_ids) : group_ids,
            "session_id"=>length(session_ids)==1 ? only(session_ids) : session_ids,
            "group_attempt_id"=>length(group_attempts)==1 ? only(group_attempts) : group_attempts,
            "statuses"=>[_experiment_value(r,"status") for r in members],"members"=>members)
        for clock in _EXPERIMENT_CLOCKS
            times=[_experiment_value(r,clock) for r in members]
            finite=success && all(t->t isa Real && isfinite(t) && t>0,times)
            summary[clock]=finite ? median(times) : nothing
            summary[clock*"_repeats"]=times
        end
        # Each logical repeat already sums its actual copies. Resource events
        # sum across repeats as well, independently of the scientific median.
        for metric in _EXPERIMENT_SUPPORT_RECOVERY_COUNTS
            counts=[_experiment_value(r,metric) for r in members]
            summary[metric]=all(_experiment_support_count,counts) ? sum(counts) : nothing
        end
        for key in ("cluster_id","pooled_cluster_id","stratum_id")
            summary[key]=_experiment_field(firstrow,key)
        end
        summary["stratum_id"]=_experiment_report_stratum(firstrow)
        summary["time_limit"]=_experiment_value(firstrow,"time_limit")
        push!(result,summary)
    end
    result
end

function _experiment_unique_rows(rows)
    mapped=Dict{Tuple,Any}()
    for row in rows
        slot=_experiment_slot(row)
        haskey(mapped,slot) && throw(ArgumentError("duplicate selected input/start/setting: $slot"))
        mapped[slot]=row
    end
    mapped
end

function _experiment_exact_pair(lower,upper)
    try
        lo,hi=_runtime_exact_rational(lower),_runtime_exact_rational(upper)
        lo<=hi ? (lo,hi) : nothing
    catch
        nothing
    end
end

function _experiment_current_interval(row)
    available=_experiment_value(row,"final_current_interval_available")
    if _experiment_value(row,"final_criticality_source")!==nothing
        available in (true,1) || return nothing
        iterate=_experiment_value(row,"final_criticality_iterate")
        iterate!==nothing && iterate==_experiment_value(row,"iterations") || return nothing
        _comparator_exact_point_equal(_experiment_value(row,"final_criticality_point"),
            _experiment_value(row,"x_final")) || return nothing
        _experiment_value(row,"final_criticality_source") in
            ("reference_beta_one","native_converted",:reference_beta_one,:native_converted) || return nothing
        interval=_experiment_exact_pair(_experiment_value(row,"final_crit_lower"),_experiment_value(row,"final_crit_upper"))
        theta=_experiment_exact_pair(_experiment_value(row,"final_criticality_theta_lower"),
            _experiment_value(row,"final_criticality_theta_upper"))
        (interval===nothing || theta===nothing) && return nothing
        return try
            beta=_runtime_exact_rational(_experiment_value(row,"final_criticality_beta"))
            beta>0 || return nothing
            source=string(_experiment_value(row,"final_criticality_source"))
            source=="reference_beta_one" && beta!=1 && return nothing
            lower=min(1,inv(beta))*(-theta[2]);upper=max(1,inv(beta))*(-theta[1])
            interval[1]<=lower && interval[2]>=upper ? interval : nothing
        catch
            nothing
        end
    end
    # Reference-only fields do not establish a certificate at the final point.
    current=_experiment_value(row,"certificate_current")
    current in (true,1) || return nothing
    iterate=_experiment_value(row,"certificate_iterate")
    iterate!==nothing && iterate==_experiment_value(row,"iterations") || return nothing
    _comparator_exact_point_equal(_experiment_value(row,"certificate_point"),
        _experiment_value(row,"x_final")) || return nothing
    _experiment_exact_pair(_experiment_value(row,"crit_lower"),_experiment_value(row,"crit_upper"))
end

function _experiment_selection_task(row,phase)
    task=Dict{String,Any}(string(k)=>deepcopy(v) for (k,v) in pairs(row))
    task["source_task_key"]=_experiment_key(row)
    pop!(task,"key",nothing); pop!(task,"task_key",nothing)
    task["phase"]=phase
    if phase=="accuracy"
        task["gap_abs"]=1e-10; task["gap_rel"]=1e-4
    end
    task
end

"""
Select both members of time/status accuracy cases, deduplicating fixed accuracy
slots. Timing cases use either clock and a winning ratio in [1.05,1.10).
Status cases require a current-point certified interval intersecting [0,10τ].
The returned tasks retain source_task_key and need fresh logical identities.
"""
function experiment_close_calls(counting,timing;pairs=experiment_pairs(),fixed=experiment_work(:accuracy),floor=0.0)
    counted=_experiment_unique_rows(counting)
    timed=_experiment_unique_rows(experiment_timing_summary(timing))
    excluded=Set(_experiment_slot.(fixed)); selected=Dict{Tuple,Dict{String,Any}}()
    cases=Dict{String,Any}[]; unclassified=Dict{String,Any}[]
    for pair in pairs
        left,right=string(_experiment_field(pair,"left")),string(_experiment_field(pair,"right"))
        inputs=sort!(unique([slot[1:2] for slot in keys(counted) if slot[3] in (left,right)]);by=string)
        for input in inputs
            ls,rs=(input...,left),(input...,right)
            haskey(counted,ls) && haskey(counted,rs) || continue
            l,r=counted[ls],counted[rs]; reasons=String[]
            for clock in ("primary_seconds","inclusive_seconds")
                haskey(timed,ls) && haskey(timed,rs) || continue
                lt,rt=timed[ls],timed[rs]
                _experiment_success(lt["status"]) && _experiment_success(rt["status"]) || continue
                lt[clock]!==nothing && rt[clock]!==nothing || continue
                compared=experiment_time_comparison(lt[clock*"_repeats"],rt[clock*"_repeats"];floor)
                winning_ratio=compared.direction==:left ? compared.right_over_left : compared.left_over_right
                compared.direction!=:tie && winning_ratio<1.10 && push!(reasons,clock)
            end
            lstatus,rstatus=_experiment_value(l,"status"),_experiment_value(r,"status")
            discrepancy=!_experiment_unavailable(lstatus) && !_experiment_unavailable(rstatus) &&
                xor(_experiment_success(lstatus),_experiment_success(rstatus))
            if discrepancy
                failed=_experiment_success(lstatus) ? r : l
                interval=_experiment_current_interval(failed)
                tolerance=try _runtime_exact_rational(_experiment_value(failed,"tolerance")) catch; nothing end
                if interval===nothing || tolerance===nothing || tolerance<0
                    push!(unclassified,Dict("pair"=>_experiment_field(pair,"id"),"instance_key"=>input[1],
                        "start_id"=>input[2],"reason"=>"current certified criticality interval unavailable"))
                elseif interval[1]<=10tolerance
                    push!(reasons,"status")
                end
            end
            isempty(reasons) && continue
            push!(cases,Dict("pair"=>_experiment_field(pair,"id"),"instance_key"=>input[1],
                "start_id"=>input[2],"left"=>left,"right"=>right,"reasons"=>reasons))
            for (slot,row) in ((ls,l),(rs,r))
                slot in excluded || (selected[slot]=_experiment_selection_task(row,"accuracy"))
            end
        end
    end
    tasks=[selected[k] for k in sort!(collect(keys(selected));by=string)]
    (;tasks,cases,unclassified)
end

"""Select non-first-start successes at 85 s (426 s on robust), plus time limits."""
function experiment_boundary_work(counting)
    selected=Dict{Tuple,Dict{String,Any}}()
    for row in counting
        _experiment_field(row,"start_id")==1 && continue
        status=_experiment_value(row,"status")
        inclusive=_experiment_value(row,"inclusive_seconds")
        threshold=string(_experiment_field(row,"block"))=="robust" ? 426. : 85.
        near=_experiment_success(status) && inclusive isa Real && isfinite(inclusive) && inclusive>=threshold
        if near || string(status)=="fail_time"
            selected[_experiment_slot(row)]=_experiment_selection_task(row,"boundary")
        end
    end
    [selected[k] for k in sort!(collect(keys(selected));by=string)]
end

"""Compare exact statuses/counts in an accuracy run; timing never changes its result."""
function experiment_accuracy_audit(original,repeated;metrics=EXPERIMENT_AUDIT_COUNTS)
    repeated===nothing && return Dict("classification"=>"unclassified","reason"=>"accuracy result unavailable")
    changed=String[]; unavailable=String[]
    _experiment_value(original,"status")==_experiment_value(repeated,"status") || push!(changed,"status")
    for metric in metrics
        left,right=_experiment_value(original,metric),_experiment_value(repeated,metric)
        if left===nothing && right===nothing && !(string(metric) in ("iterations",EXPERIMENT_RATIO_COUNTS...))
            continue
        end
        if left===nothing || right===nothing || ismissing(left) || ismissing(right)
            push!(unavailable,string(metric))
        elseif left!=right
            push!(changed,string(metric))
        end
    end
    classification=!isempty(changed) ? "unresolved" : !isempty(unavailable) ? "unclassified" : "confirmed"
    Dict("classification"=>classification,"changed"=>changed,"unavailable"=>unavailable,
        "source_task_key"=>_experiment_key(original),"task_key"=>_experiment_key(repeated))
end

function _experiment_report_stratum(row)
    stored=_experiment_field(row,"stratum_id")
    stored!==nothing && return string(stored)
    join((string(_experiment_field(row,key,"-")) for key in ("d","q","m","h")),"/")
end

function _experiment_failure_cap(row,metric)
    caps=_experiment_field(row,"caps",Dict())
    if metric in _EXPERIMENT_CLOCKS
        return _experiment_value(row,"time_limit",_experiment_field(caps,"time_limit"))
    end
    if metric=="model_calls"
        explicit=_experiment_value(row,"maxcalls",_experiment_field(caps,"maxcalls"))
        explicit!==nothing && return explicit
    end
    # A work cap is not automatically a cap on another counter.
    _experiment_field(_experiment_field(row,"metric_caps",Dict()),metric)
end

"""
Build paired right/left costs for one prescribed comparison and metric. Count
values are exact; clocks use successful complete triples. Metadata retains
cluster and selected session/group provenance for aggregate and profile exports.
"""
function experiment_pair_rows(counting,timing;pair,metric="primary_seconds",floor=0.0)
    name=string(metric); is_time=name in _EXPERIMENT_CLOCKS
    threshold=is_time ? _experiment_floor(floor) : 0.0
    source=is_time ? experiment_timing_summary(timing) : collect(counting)
    mapped=_experiment_unique_rows(source)
    left,right=string(_experiment_field(pair,"left")),string(_experiment_field(pair,"right"))
    slots=sort!(unique([slot[1:2] for slot in keys(mapped) if slot[3] in (left,right)]);by=string)
    result=Dict{String,Any}[]
    for input in slots
        l=get(mapped,(input...,left),nothing); r=get(mapped,(input...,right),nothing)
        sample=l===nothing ? r : l
        lc,rc=_experiment_value(l,name),_experiment_value(r,name)
        ls,rs=_experiment_value(l,"status"),_experiment_value(r,"status")
        affected=is_time && any(v->v isa Real && v<threshold,(lc,rc))
        lc=is_time && lc isa Real ? max(lc,threshold) : lc
        rc=is_time && rc isa Real ? max(rc,threshold) : rc
        push!(result,Dict{String,Any}("pair"=>_experiment_field(pair,"id"),"left_setting"=>left,
            "right_setting"=>right,"block"=>_experiment_field(sample,"block"),"instance_key"=>input[1],
            "start_id"=>input[2],"metric"=>name,"left"=>lc,"right"=>rc,
            "left_status"=>ls,"right_status"=>rs,"left_cap"=>_experiment_failure_cap(l,name),
            "right_cap"=>_experiment_failure_cap(r,name),"cap_metric"=>name,
            "cluster_id"=>_experiment_field(sample,"cluster_id"),
            "pooled_cluster_id"=>_experiment_field(sample,"pooled_cluster_id"),
            "stratum_id"=>_experiment_report_stratum(sample),"floor_affected"=>affected,
            "left_group_id"=>_experiment_field(l,"group_id"),"right_group_id"=>_experiment_field(r,"group_id"),
            "left_group_attempt_id"=>_experiment_field(l,"group_attempt_id"),
            "right_group_attempt_id"=>_experiment_field(r,"group_attempt_id"),
            "left_session_id"=>_experiment_field(l,"session_id"),"right_session_id"=>_experiment_field(r,"session_id"),
            "left_row"=>l,"right_row"=>r))
    end
    result
end

"""Per-block win/tie/loss counts, with exact count comparisons and descriptive times."""
function experiment_scorecards(counting,timing;pairs=experiment_pairs(),
        metrics=(EXPERIMENT_RATIO_COUNTS...,"primary_seconds","inclusive_seconds"),floor=0.0)
    counted=collect(counting); timed=collect(timing); result=Dict{String,Any}[]
    for pair in pairs, metric in metrics
        name=string(metric); is_time=name in _EXPERIMENT_CLOCKS
        paired=experiment_pair_rows(counted,timed;pair,metric=name,floor)
        for block in sort!(unique(string(r["block"]) for r in paired))
            rows=filter(r->string(r["block"])==block,paired)
            eligible=filter(r->!_experiment_unavailable(r["left_status"]) &&
                !_experiment_unavailable(r["right_status"]),rows)
            joint=filter(r->_experiment_success(r["left_status"]) &&
                _experiment_success(r["right_status"]),eligible)
            wins=0; losses=0; ties=0; ratios=Float64[]; raw=Any[]; unavailable=0
            for row in joint
                lc,rc=row["left"],row["right"]
                if !(lc isa Real && rc isa Real && isfinite(lc) && isfinite(rc))
                    unavailable+=1; continue
                end
                direction=if is_time
                    l,r=row["left_row"],row["right_row"]
                    experiment_time_comparison(l[name*"_repeats"],r[name*"_repeats"];floor).direction
                else
                    lc<rc ? :left : lc>rc ? :right : :tie
                end
                wins+=direction==:left; losses+=direction==:right; ties+=direction==:tie
                if (is_time || name in EXPERIMENT_RATIO_COUNTS) && lc>0 && rc>0
                    push!(ratios,Float64(rc)/Float64(lc))
                end
                !is_time && push!(raw,Dict("instance_key"=>row["instance_key"],"start_id"=>row["start_id"],
                    "left"=>lc,"right"=>rc))
            end
            ratio_allowed=is_time || name in EXPERIMENT_RATIO_COUNTS &&
                all(r->r["left"] isa Real && r["right"] isa Real && r["left"]>0 && r["right"]>0,joint)
            push!(result,Dict{String,Any}("block"=>block,"pair"=>_experiment_field(pair,"id"),
                "left"=>_experiment_field(pair,"left"),"right"=>_experiment_field(pair,"right"),
                "metric"=>name,"wins"=>wins,"ties"=>ties,"losses"=>losses,"joint_success"=>length(joint),
                "eligible"=>length(eligible),"excluded"=>length(eligible)-length(joint),"unavailable"=>unavailable,
                "median_paired_ratio"=>ratio_allowed && !isempty(ratios) ? median(ratios) : nothing,
                "floor_affected"=>count(r->r["floor_affected"],rows),
                "chance_level"=>is_time ? "under no real difference, up to 5% of inputs show a win each way" : nothing,
                "metric_kind"=>ratio_allowed ? "ratio" : "raw","raw_pairs"=>raw))
        end
    end
    result
end

"""
Figure-ready profile rows for one pair, or `pair=nothing` for an eligible-panel
overview. Every all-failed task retains denominator one. N/A rows are explicit
and carry no ratio. A zero-capable count is rejected rather than shifted.
"""
function experiment_profile_rows(counting,timing;pair=nothing,metric="primary_seconds",floor=0.0)
    name=string(metric); is_time=name in _EXPERIMENT_CLOCKS
    source=is_time ? experiment_timing_summary(timing) : collect(counting)
    methods=pair===nothing ? sort!(unique(string(_experiment_field(r,"setting")) for r in source)) :
        [string(_experiment_field(pair,"left")),string(_experiment_field(pair,"right"))]
    selected=filter(r->string(_experiment_field(r,"setting")) in methods,source)
    !is_time && experiment_metric_kind(name,selected)!=:ratio &&
        throw(ArgumentError("$name must be exported as raw paired counts"))
    mapped=_experiment_unique_rows(selected)
    inputs=sort!(unique(slot[1:2] for slot in keys(mapped));by=string)
    output=Dict{String,Any}[]
    for input in inputs
        members=Dict(m=>get(mapped,(input...,m),nothing) for m in methods)
        statuses=Dict(m=>_experiment_value(row,"status") for (m,row) in members)
        costs=Dict(m=>_experiment_value(row,name) for (m,row) in members)
        profiled=experiment_profile_ratios(costs,statuses;eligible=methods,metric=name,floor)
        sample=first(row for row in values(members) if row!==nothing)
        for method in methods
            row=members[method]
            push!(output,Dict{String,Any}("block"=>_experiment_field(sample,"block"),
                "pair"=>pair===nothing ? "overview" : _experiment_field(pair,"id"),
                "instance_key"=>input[1],"start_id"=>input[2],"setting"=>method,"metric"=>name,
                "status"=>statuses[method],"cost"=>costs[method],"ratio"=>get(profiled.ratios,method,nothing),
                "eligible"=>profiled.eligible,"denominator"=>profiled.denominator,
                "all_failed"=>profiled.all_failed,"unavailable_reason"=>_experiment_unavailable(statuses[method]) ?
                    _experiment_value(row,"reason","setting unavailable") : nothing,
                "group_id"=>_experiment_field(row,"group_id"),"session_id"=>_experiment_field(row,"session_id"),
                "group_attempt_id"=>_experiment_field(row,"group_attempt_id"),
                "floor_affected"=>profiled.floor_affected))
        end
    end
    output
end

"""Tabulate selected counting and three-repeat statuses without averaging failures."""
function experiment_status_changes(counting,timing)
    counted=_experiment_unique_rows(counting)
    [Dict{String,Any}("instance_key"=>_experiment_field(row,"instance_key"),
        "start_id"=>_experiment_field(row,"start_id"),"setting"=>_experiment_field(row,"setting"),
        "block"=>_experiment_field(row,"block"),"counting_status"=>
            _experiment_value(get(counted,_experiment_slot(row),nothing),"status"),
        "timing_status"=>row["status"],"timing_statuses"=>row["statuses"],"group_id"=>row["group_id"],
        "session_id"=>row["session_id"],"valid_group"=>row["valid"],
        "group_attempt_id"=>row["group_attempt_id"],
        "status_changed"=>any(s->s!=_experiment_value(get(counted,_experiment_slot(row),nothing),"status"),row["statuses"]))
        for row in experiment_timing_summary(timing)]
end

"""Preserve the counting status as primary while listing a second-session outcome."""
function experiment_boundary_changes(counting,boundary)
    primary=_experiment_unique_rows(counting)
    (begin
        firstrow=get(primary,_experiment_slot(row),nothing)
        counting_interval=_experiment_current_interval(firstrow)
        boundary_interval=_experiment_current_interval(row)
        Dict{String,Any}("source_task_key"=>_experiment_key(firstrow),"task_key"=>_experiment_key(row),
            "block"=>_experiment_field(row,"block"),"instance_key"=>_experiment_field(row,"instance_key"),
            "start_id"=>_experiment_field(row,"start_id"),"setting"=>_experiment_field(row,"setting"),
            "counting_status"=>_experiment_value(firstrow,"status"),"boundary_status"=>_experiment_value(row,"status"),
            "status_changed"=>firstrow===nothing ? nothing : _experiment_value(firstrow,"status")!=_experiment_value(row,"status"),
            "counting_session_id"=>_experiment_field(firstrow,"session_id"),
            "boundary_session_id"=>_experiment_field(row,"session_id"),
            "counting_crit_lower"=>counting_interval===nothing ? nothing : counting_interval[1],
            "counting_crit_upper"=>counting_interval===nothing ? nothing : counting_interval[2],
            "boundary_crit_lower"=>boundary_interval===nothing ? nothing : boundary_interval[1],
            "boundary_crit_upper"=>boundary_interval===nothing ? nothing : boundary_interval[2])
    end for row in boundary)
end

"""Stream explicit success, unavailable and distinct cap/solver failure categories."""
function experiment_status_rows(rows)
    (begin
        status=string(_experiment_value(row,"status")); out=Dict{String,Any}(
            string(key)=>_experiment_value(row,key) for key in experiment_report_schemas()[:statuses])
        category=status=="success" ? "success" : _experiment_unavailable(_experiment_value(row,"status")) ?
            "unavailable" : status=="fail_time" ? "time_cap" : status=="fail_maxit" ? "iteration_cap" :
            status=="fail_maxsolves" ? "solve_cap" : "solver_or_numerical"
        out["task_key"]=_experiment_key(row); out["failure_category"]=category
        out["reason"]=_experiment_value(row,"reason",_experiment_value(row,"termination_reason"))
        out["group_id"]=_experiment_field(row,"group_id",_experiment_field(row,"group_key"))
        out
    end for row in rows)
end

function _experiment_pair_stat(rows;pooled=false,blocks=_EXPERIMENT_BLOCKS)
    used=filter(r->r["used"],rows)
    isempty(used) && return (mean=nothing,totals=nothing,blocks=Dict{String,Float64}())
    logs=Dict{String,Vector{Float64}}()
    totals=Dict{String,Tuple{Float64,Float64}}()
    for row in used
        block=row["block"]; left,right=row["left_cost"],row["right_cost"]
        push!(get!(logs,block,Float64[]),log(right)-log(left))
        l,r=get(totals,block,(0.,0.)); totals[block]=(l+left,r+right)
    end
    block_values=Dict(b=>exp(mean(values)) for (b,values) in logs)
    if pooled
        all(b->haskey(logs,b),blocks) || return (mean=nothing,totals=nothing,blocks=block_values)
        return (mean=exp(mean(mean(logs[b]) for b in blocks)),
            totals=exp(mean(log(totals[b][2]/totals[b][1]) for b in blocks)),blocks=block_values)
    end
    (mean=exp(mean(log(r["right_cost"])-log(r["left_cost"]) for r in used)),
        totals=sum(r["right_cost"] for r in used)/sum(r["left_cost"] for r in used),blocks=block_values)
end

"""
Geometric mean of right/left input costs, with the ratio of totals secondary.
The primary sample uses joint successes. Bootstrap resamples whole generating
draws within block/stratum; pooled means assign each of the five blocks weight
1/5 and join rows by pooled_cluster_id. Shared-draw membership is a stratum, so
linked main/C1 draws are resampled together without losing a block.

`cap_sensitivity=true` is a separately labelled counterfactual failure-cap cost
calculation. Failed costs must be supplied as left_cap/right_cap;
The only count cap used here is the explicit model_calls resource cap, also
labelled by cap_metric. Gradient/function/penalty evaluations and model_solves
have no corresponding cap and never receive imputed failure costs. The default
uses 10000 deterministic draws.
"""
function experiment_aggregate(rows;metric="primary_seconds",bootstrap=10000,seed=730241,
        pooled=false,cap_sensitivity=false,blocks=_EXPERIMENT_BLOCKS)
    bootstrap isa Integer && bootstrap>0 || throw(ArgumentError("bootstrap count must be positive"))
    name=string(metric)
    name in (_EXPERIMENT_CLOCKS...,EXPERIMENT_RATIO_COUNTS...) ||
        throw(ArgumentError("$name is a raw paired-count metric"))
    cap_sensitivity && !(name in _EXPERIMENT_CLOCKS || name=="model_calls") &&
        throw(ArgumentError("$name has no prescribed failure-cost cap"))
    blocks=string.(collect(blocks))
    pooled && length(blocks)!=5 && throw(ArgumentError("pooled reports require five equally weighted blocks"))
    source=collect(rows)
    !pooled && length(unique(string(_experiment_field(r,"block")) for r in source))>1 &&
        throw(ArgumentError("aggregate one block at a time, or request equal-block pooling"))
    normalized=Dict{String,Any}[]; excluded_na=0; joint=0; left_success=0; right_success=0
    for row in source
        ls,rs=_experiment_field(row,"left_status"),_experiment_field(row,"right_status")
        if _experiment_unavailable(ls) || _experiment_unavailable(rs)
            excluded_na+=1; continue
        end
        lsuccess,rsuccess=_experiment_success(ls),_experiment_success(rs)
        left_success+=lsuccess; right_success+=rsuccess; joint+=lsuccess && rsuccess
        lsuccess && _experiment_positive(_experiment_field(row,"left"),"successful left cost")
        rsuccess && _experiment_positive(_experiment_field(row,"right"),"successful right cost")
        if cap_sensitivity && !(lsuccess && rsuccess) && name in EXPERIMENT_RATIO_COUNTS
            _experiment_field(row,"cap_metric")==name ||
                throw(ArgumentError("an explicit cap for counter $name is required"))
        end
        used=lsuccess && rsuccess || cap_sensitivity
        lc=lsuccess ? _experiment_field(row,"left") : cap_sensitivity ? _experiment_field(row,"left_cap") : nothing
        rc=rsuccess ? _experiment_field(row,"right") : cap_sensitivity ? _experiment_field(row,"right_cap") : nothing
        if used
            lc=_experiment_positive(lc,"left cost or explicit failure cap")
            rc=_experiment_positive(rc,"right cost or explicit failure cap")
        end
        cluster=_experiment_field(row,pooled ? "pooled_cluster_id" : "cluster_id")
        pooled && cluster===nothing && throw(ArgumentError("pooled_cluster_id is required to preserve shared draws"))
        cluster===nothing && throw(ArgumentError("generating-draw cluster_id is required"))
        stratum=_experiment_field(row,"stratum_id")
        stratum===nothing && throw(ArgumentError("stratum_id is required"))
        block=string(_experiment_field(row,"block"))
        pooled && !(block in blocks) && throw(ArgumentError("unknown pooled block $block"))
        push!(normalized,Dict("block"=>block,"cluster"=>string(cluster),"stratum"=>string(stratum),
            "used"=>used,"left_cost"=>lc,"right_cost"=>rc))
    end
    point=_experiment_pair_stat(normalized;pooled,blocks)
    clusters=Dict{Tuple,Vector{Any}}()
    for row in normalized
        identity=pooled ? (row["stratum"],row["cluster"]) : (row["block"],row["stratum"],row["cluster"])
        push!(get!(clusters,identity,Any[]),row)
    end
    strata=Dict{Tuple,Vector{Tuple}}()
    for (identity,members) in clusters
        membership=Tuple(sort!(unique(r["block"] for r in members)))
        stratum=pooled ? (first(identity),membership) : (identity[1],identity[2])
        push!(get!(strata,stratum,Tuple[]),identity)
    end
    for ids in values(strata)
        sort!(ids;by=string)
    end
    rng=StableRNG(seed); draws=Union{Nothing,Float64}[]; block_draws=Dict{String,Float64}[]
    for _ in 1:bootstrap
        sampled=Any[]
        for stratum in sort!(collect(keys(strata));by=string)
            ids=strata[stratum]
            for _ in eachindex(ids)
                append!(sampled,clusters[ids[rand(rng,1:length(ids))]])
            end
        end
        statistic=_experiment_pair_stat(sampled;pooled,blocks)
        push!(draws,statistic.mean); push!(block_draws,statistic.blocks)
    end
    finite=Float64[x for x in draws if x!==nothing && isfinite(x)]
    interval=isempty(finite) ? nothing : [quantile(finite,.025),quantile(finite,.975)]
    Dict{String,Any}("metric"=>name,"analysis"=>cap_sensitivity ?
            "counterfactual_failure_cap_costs" : "joint_success",
        "failure_cost_qualification"=>!cap_sensitivity ? nothing : name in _EXPERIMENT_CLOCKS ?
            "Wall caps are inclusive. Imputing that cap as primary time is a counterfactual cost, not a lower bound on successful primary cost." :
            "The configured model-call cap is a counterfactual failure cost, not a bound on the cost of a successful solve.",
        "ratio_direction"=>"right_over_left","geometric_mean"=>point.mean,"ratio_of_totals"=>point.totals,
        "eligible"=>length(normalized),"unavailable"=>excluded_na,"joint_success"=>joint,
        "left_success"=>left_success,"right_success"=>right_success,"excluded"=>length(normalized)-joint,
        "used"=>count(r->r["used"],normalized),"clusters"=>length(clusters),
        "bootstrap_seed"=>seed,"bootstrap_resamples"=>bootstrap,"bootstrap_valid"=>length(finite),
        "interval_95"=>interval,"bootstrap_values"=>draws,"bootstrap_block_values"=>block_draws,
        "cluster_ids"=>[collect(k) for k in sort!(collect(keys(clusters));by=string)],
        "block_values"=>point.blocks,"block_weights"=>pooled ? Dict(b=>.2 for b in blocks) :
            Dict(b=>1. for b in unique(r["block"] for r in normalized)))
end

"""Stream replicate statistics with their seed and generating-draw provenance."""
function experiment_bootstrap_rows(aggregate;block=nothing,pair=nothing)
    (Dict{String,Any}("block"=>block,"pair"=>pair,"metric"=>aggregate["metric"],
        "analysis"=>aggregate["analysis"],"bootstrap_seed"=>aggregate["bootstrap_seed"],
        "replicate"=>k,"value"=>value,"block_values"=>aggregate["bootstrap_block_values"][k],
        "cluster_ids"=>aggregate["cluster_ids"])
        for (k,value) in enumerate(aggregate["bootstrap_values"]))
end

"""Disjoint assessment/certification/remaining-production times; fallback is nested."""
function experiment_time_shares(row)
    total=_experiment_value(row,"inclusive_seconds",_experiment_value(row,"time_inclusive"))
    primary=_experiment_value(row,"primary_seconds",_experiment_value(row,"time_total"))
    assessment=_experiment_value(row,"time_assess")
    certification=_experiment_value(row,"time_certify")
    fallback=_experiment_value(row,"time_fallback",_experiment_value(row,"fallback_seconds"))
    complete=all(v->v isa Real && isfinite(v) && v>=0,(total,primary,assessment,certification))
    consistent=complete && isapprox(total,primary+assessment;atol=1e-9,rtol=1e-6) && primary>=certification
    rest=consistent ? primary-certification : nothing
    fallback_valid=fallback===nothing || fallback isa Real && isfinite(fallback) && fallback>=0 &&
        rest!==nothing && fallback<=rest+1e-9
    Dict{String,Any}("task_key"=>_experiment_key(row),"status"=>!complete ? "unavailable" :
        consistent && fallback_valid ? "valid" : "inconsistent",
        "total_seconds"=>total,"assessment_seconds"=>assessment,"certification_seconds"=>certification,
        "production_rest_seconds"=>rest,"fallback_seconds"=>fallback,
        "fallback_is_subset_of"=>"production_rest_seconds")
end

function _experiment_audit_status(violations,complete)
    !isempty(violations) ? "invalid" : complete ? "valid" : "unavailable"
end

function _experiment_child_matches(child,row;kind=nothing)
    recorded_kind=_experiment_field(child,"kind")
    kind!==nothing && recorded_kind!==nothing && string(recorded_kind)!=kind && return false
    expected=_experiment_field(row,"copy_index",1)
    _experiment_field(child,"copy_index",expected)==expected
end

"""
Audit saved exact endpoints and witnesses without re-solving certificates.
`models`, `skips`, and `histories` are streamed child records supplied by the
store. Missing or incomplete evidence is unavailable. Accepted TR bounds use
the exact engine Float64(0.1) threshold; the observed Lipschitz bound is strictly below l.
"""
function experiment_audit(row;models=nothing,skips=nothing,histories=nothing)
    result=Dict{String,Any}()
    config=Dict(string(k)=>_experiment_value(row,k) for k in ("gap_abs","gap_rel","tolerance"))
    intervals=models===nothing ? nothing : filter(m->_experiment_child_matches(m,row;kind="model_problem"),collect(models))
    required=all(v->v!==nothing,values(config))
    certified=intervals===nothing ? Any[] : filter(m->string(_experiment_field(m,"status"))=="certified",intervals)
    certificate_valid=if !isempty(certified) && required
        try
            _runtime_certificate_ok(Dict("metrics"=>Dict("model_problems_detail"=>certified)),
                P2Config(;gap_abs=config["gap_abs"],gap_rel=config["gap_rel"],tolerance=config["tolerance"]))
        catch
            false
        end
    else
        nothing
    end
    certificate_complete=intervals!==nothing && !isempty(intervals) && length(certified)==length(intervals)
    result["certificates"]=Dict("status"=>certificate_valid===nothing ? "unavailable" :
            !certificate_valid ? "invalid" : certificate_complete ? "valid" : "unavailable",
        "model_snapshots"=>intervals===nothing ? nothing : length(intervals),
        "certified_snapshots"=>length(certified),"complete"=>certificate_complete)
    current=_experiment_current_interval(row)
    if _experiment_success(_experiment_value(row,"status"))
        reference=if intervals!==nothing && required
            try _comparator_reference_proof(intervals,config,_experiment_value(row,"iterations"),
                _experiment_value(row,"crit_upper")) catch; (snapshots=0,valid=false) end
        else
            (snapshots=0,valid=false)
        end
        endpoints_match=current!==nothing && any(something(intervals,[])) do model
            try
                string(_experiment_field(model,"status"))=="certified" &&
                    string(_experiment_field(model,"phase")) in ("native","assessment") &&
                    _runtime_exact_rational(_experiment_field(model,"beta"))==1 &&
                    _experiment_field(model,"k")==_experiment_value(row,"iterations") &&
                    current[1]==-_runtime_exact_rational(_experiment_field(model,"upper")) &&
                    current[2]==-_runtime_exact_rational(_experiment_field(model,"lower"))
            catch
                false
            end
        end
        available=intervals!==nothing && !isempty(intervals) && required
        result["success"]=Dict("status"=>!available ? "unavailable" :
                current!==nothing && reference.valid && endpoints_match ? "valid" : "invalid",
            "current_point"=>current!==nothing,"reference_snapshots"=>reference.snapshots,
            "reference_valid"=>reference.valid,"endpoints_match"=>endpoints_match)
    else
        result["success"]=Dict("status"=>"not_applicable")
    end
    witnesses=skips===nothing ? nothing : filter(w->_experiment_child_matches(w,row;kind="skip"),collect(skips))
    count_expected=_experiment_value(row,"assessment_skips")
    invalid=witnesses===nothing ? Int[] : findall(w->!_comparator_skip_valid(w;
        configured_tolerance=config["tolerance"]),witnesses)
    skip_complete=witnesses!==nothing && count_expected isa Integer && length(witnesses)==count_expected &&
        config["tolerance"]!==nothing
    result["skips"]=Dict("status"=>_experiment_audit_status(invalid,skip_complete),
        "recorded"=>witnesses===nothing ? nothing : length(witnesses),"expected"=>count_expected,
        "invalid_witnesses"=>invalid)
    trace=histories===nothing ? nothing : filter(h->_experiment_child_matches(h,row) &&
        (string(_experiment_field(h,"status"))=="accepted" || _experiment_field(h,"accepted")==true),collect(histories))
    method=string(_experiment_value(row,"method",_experiment_field(row,"setting")))
    expected=_experiment_value(row,"iterations")
    trace_complete=trace!==nothing && expected isa Integer && expected>=0 && length(trace)==expected &&
        Set(_experiment_field(h,"k") for h in trace)==Set(0:expected-1)
    if method in ("regularization","TR")
        violations=Any[]; missing=0
        for record in something(trace,[])
            value=_experiment_field(record,"tr_ratio",_experiment_field(record,"tr_ratio_bounds"))
            bound=try _comparator_bound_pair(value) catch; nothing end
            if bound===nothing
                missing+=1
            elseif bound[1]<_runtime_exact_rational(0.1)
                push!(violations,_experiment_field(record,"k"))
            end
        end
        result["trust_ratio"]=Dict("status"=>_experiment_audit_status(violations,trace_complete && missing==0),
            "accepted_rows"=>trace===nothing ? nothing : length(trace),"unavailable"=>missing,"violations"=>violations)
    end
    if method in ("lipschitz","Liu")
        l=try _runtime_exact_rational(_experiment_value(row,"liu_l")) catch; nothing end
        m=_experiment_value(row,"m"); violations=Any[]; missing=0; observed=0
        for record in something(trace,[])
            bounds=_experiment_field(record,"Lhat")
            if !(bounds isa AbstractVector) || !(m isa Integer) || l===nothing
                missing+=1; continue
            end
            missing+=abs(length(bounds)-m)
            for (component,value) in enumerate(bounds)
                bound=try _comparator_bound_pair(value) catch; nothing end
                if bound===nothing
                    missing+=1
                else
                    observed+=1
                    bound[2]<l || push!(violations,Dict("k"=>_experiment_field(record,"k"),"component"=>component))
                end
            end
        end
        complete=trace_complete && l!==nothing && l>0 && m isa Integer && observed==m*expected && missing==0
        result["observed_bound"]=Dict("status"=>_experiment_audit_status(violations,complete),
            "l"=>_experiment_value(row,"liu_l"),"observed_components"=>observed,
            "unavailable"=>missing,"violations"=>violations)
    end
    result
end

"""Stream native certificate bands with stored beta/gap and supplied envelope constants."""
function experiment_rate_rows(row,histories;models=[],constants=Dict())
    native=Dict{Any,Any}(); reference=Dict{Any,Any}()
    for model in models
        _experiment_child_matches(model,row;kind="model_problem") || continue
        string(_experiment_field(model,"status"))=="certified" || continue
        phase=string(_experiment_field(model,"phase")); k=_experiment_field(model,"k")
        phase=="native" && (native[k]=model)
        beta=try _runtime_exact_rational(_experiment_field(model,"beta")) catch; nothing end
        beta==1 && phase in ("native","assessment") && (reference[k]=model)
    end
    (begin
        k=_experiment_field(history,"k"); model=get(native,k,nothing); ref=get(reference,k,nothing)
        out=Dict{String,Any}("task_key"=>_experiment_key(row),"setting"=>_experiment_field(row,"setting"),
            "block"=>_experiment_field(row,"block"),"instance_key"=>_experiment_field(row,"instance_key"),
            "start_id"=>_experiment_field(row,"start_id"),"k"=>k,
            "native_beta"=>_experiment_field(model,"beta",_experiment_field(history,"beta")),
            "native_theta_lower"=>_experiment_field(model,"lower",_experiment_field(history,"theta_lower")),
            "native_theta_upper"=>_experiment_field(model,"upper",_experiment_field(history,"theta_upper")),
            "native_gap"=>_experiment_field(model,"gap"),"gap_abs"=>_experiment_value(row,"gap_abs"),
            "gap_rel"=>_experiment_value(row,"gap_rel"),"vnorm"=>_experiment_field(history,"vnorm"),
            "reference_theta_lower"=>_experiment_field(ref,"lower"),
            "reference_theta_upper"=>_experiment_field(ref,"upper"),
            "rate_completion"=>_experiment_value(row,"rate_completion",_experiment_value(row,"rate_outcome")),
            "solver_status"=>_experiment_value(row,"status"),
            "quadratic_upper_applicable"=>string(_experiment_field(row,"block"))!="c1")
        merge!(out,Dict(string(key)=>value for (key,value) in pairs(constants)))
        out
    end for history in histories if _experiment_child_matches(history,row))
end

"""
Fixed figure-data schemas. `task_key` identifies selected work; source_task_key
links paired follow-up work. Structured/exact rational cells are JSON encoded.
The streaming writer accepts dictionaries or named tuples and never collects
its input. Raw child call/time rows retain copy, session and selected group IDs.
"""
function experiment_report_schemas()
    Dict{Symbol,Vector{String}}(
        :scorecards=>["block","pair","left","right","metric","wins","ties","losses","joint_success",
            "eligible","excluded","unavailable","metric_kind","median_paired_ratio","floor_affected","chance_level"],
        :profiles=>["block","pair","instance_key","start_id","setting","metric","status","cost","ratio",
            "eligible","denominator","all_failed","unavailable_reason","group_id","group_attempt_id","session_id","floor_affected"],
        :statuses=>["task_key","phase","block","instance_key","start_id","setting","status","reason",
            "failure_category","crit_lower","crit_upper","certificate_current","current_interval_reason",
            "final_current_interval_available","final_crit_lower","final_crit_upper","final_criticality_source",
            "final_criticality_beta","final_criticality_parameter_name","final_criticality_parameter",
            "final_criticality_iterate","final_criticality_point","final_criticality_point_matches",
            "final_criticality_theta_lower","final_criticality_theta_upper",
            "session_id","group_id","group_attempt_id","support_native_errors","support_candidate_fallbacks"],
        :aggregates=>["block","pair","metric","analysis","ratio_direction","geometric_mean","ratio_of_totals",
            "eligible","unavailable","joint_success","left_success","right_success","excluded","used",
            "interval_95","bootstrap_seed","bootstrap_resamples","bootstrap_valid","clusters","cluster_ids","block_weights",
            "failure_cost_qualification"],
        :bootstrap=>["block","pair","metric","analysis","bootstrap_seed","replicate","value","block_values","cluster_ids"],
        :calls=>["task_key","phase","block","instance_key","start_id","setting","session_id","group_id","group_attempt_id",
            "replicate","copy","k","kind","model_phase","call_id","problem_id","event","status","backend",
            "beta","lower","upper","gap","precision","inner_iters","elapsed","certify_seconds","fallback",
            "continuation","precision_escalation","candidate_retry","coordinate_scale","candidate_reason","certificate_accepted"],
        :times=>["task_key","phase","block","instance_key","start_id","setting","session_id","group_id","group_attempt_id",
            "replicate","copies","copy","primary_seconds","inclusive_seconds","outer_seconds","process_cpu_seconds",
            "engine_primary_seconds","engine_inclusive_seconds","primary_total_seconds","inclusive_total_seconds",
            "outer_total_seconds","raw_copy_totals","fallback_solves"],
        :time_shares=>["task_key","status","total_seconds","assessment_seconds","certification_seconds",
            "production_rest_seconds","fallback_seconds","fallback_is_subset_of"],
        :boundary_changes=>["source_task_key","task_key","block","instance_key","start_id","setting",
            "counting_status","boundary_status","status_changed","counting_session_id","boundary_session_id",
            "counting_crit_lower","counting_crit_upper","boundary_crit_lower","boundary_crit_upper"],
        :accuracy_audit=>["source_task_key","task_key","pair","block","instance_key","start_id","setting",
            "classification","changed","unavailable","reason"],
        :accuracy_selection=>["pair","instance_key","start_id","left","right","reasons","reason"],
        :status_changes=>["block","instance_key","start_id","setting","counting_status","timing_status",
            "timing_statuses","group_id","group_attempt_id","session_id","valid_group","status_changed"],
        :paired_counts=>["block","pair","instance_key","start_id","metric","left_setting","right_setting",
            "left_status","right_status","left","right","cluster_id","pooled_cluster_id","stratum_id"],
        :rate=>["task_key","setting","block","instance_key","start_id","k","native_beta","native_theta_lower",
            "native_theta_upper","native_gap","gap_abs","gap_rel","vnorm","reference_theta_lower","reference_theta_upper",
            "alpha_star","beta_upper","criticality_envelope","displacement_envelope","rate_completion","solver_status",
            "quadratic_upper_applicable"],
        :experiments=>["task_key","phase","block","instance_key","start_id","setting","initialization","beta",
            "gap_abs","gap_rel","status","iterations","model_calls","model_solves","f_evals_scalar","grad_evals","g_evals",
            "fallback_solves","continuation_solves","precision_escalations","max_precision","candidate_retries","candidate_retry_accepted"],
        :audits=>["task_key","audit","status","expected","recorded","unavailable","violations","evidence"])
end

function _experiment_csv_cell(value)
    value===nothing || ismissing(value) ? "" : begin
        cell=value isa AbstractDict || value isa NamedTuple || value isa AbstractVector || value isa Tuple ?
            JSON.json(value) : string(value)
        occursin(r"[\",\r\n]",cell) ? "\""*replace(cell,"\""=>"\"\"")*"\"" : cell
    end
end

function _experiment_export_value(row,key)
    value=_experiment_value(row,key)
    value===nothing || ismissing(value) || return value
    key=="task_key" && return _experiment_key(row)
    alias=get(_EXPERIMENT_EXPORT_ALIASES,string(key),nothing)
    alias===nothing ? nothing : _experiment_value(row,alias)
end

"""Write a fixed-schema CSV one row at a time, returning the number of data rows."""
function experiment_write_csv(io::IO,table,rows)
    schema=get(experiment_report_schemas(),Symbol(table),nothing)
    schema===nothing && throw(ArgumentError("unknown experiment report table: $table"))
    println(io,join(schema,',')); count=0
    for row in rows
        println(io,join((_experiment_csv_cell(_experiment_export_value(row,key)) for key in schema),','))
        count+=1
    end
    count
end

function experiment_write_csv(path::AbstractString,table,rows)
    mkpath(dirname(abspath(path)))
    open(path,"w") do io
        experiment_write_csv(io,table,rows)
    end
end
