# Pure report calculations from the stored Problems 1–4 observations.
const REPORT_SETTINGS = [
    ["explicit_n$(n)_$(rule)" for rule in ("fixed","spectral") for n in 0:3];
    "objective_n3_fixed"; "parameter_fixed"; "objective_n3_spectral";
    "parameter_spectral"; "lipschitz"; "regularization"]
const REPORT_METRICS = ["iterations","model_solves","f_evals_scalar","g_evals",
    "f_evals_accepted","f_evals_rejected","g_evals_accepted_trials","g_evals_rejected_trials",
    "primary_seconds","inclusive_seconds","process_cpu_seconds","time_model","time_assess"]
const REPORT_PAIRS = [("explicit_n3_fixed","objective_n3_fixed"),
    ("explicit_n3_spectral","objective_n3_spectral"),
    ("explicit_n0_fixed","parameter_fixed"),("explicit_n0_spectral","parameter_spectral")]

applicable_settings(block;ours_only=false) = [s for s in REPORT_SETTINGS
    if (!ours_only || startswith(s,"explicit_")) && !(lowercase(block)=="c1" && s=="lipschitz")]
_report_success(r) = get(r,"problem",nothing)=="P4" ?
    get(r,"status",nothing)=="local_threshold_met" : get(r,"status",nothing)=="success"
_report_input(r) = (r["instance_key"],r["start_id"])
_report_blocks(rows) = sort!(unique(String(r["block"]) for r in rows))
_report_valid(v) = v isa Real && isfinite(v) && v >= 0
function _report_metric(row,metric)
    haskey(row,metric) && return row[metric]
    for key in ("counters","times")
        dict=get(row,key,Dict())
        haskey(dict,metric) && return dict[metric]
    end
    nothing
end
function _report_index(rows,block)
    result=Dict{Tuple{Any,Any,Any},Any}()
    for row in rows
        row["block"]==block || continue
        key=(row["instance_key"],row["start_id"],row["setting"])
        haskey(result,key) && error("Duplicate report run: $key")
        result[key]=row
    end
    result
end
_report_median(values) = isempty(values) ? nothing : median(values)

"""Every setting appears; applicability and absent runs are distinct from failures."""
function report_outcomes(rows)
    result=Dict{String,Any}[]
    for block in _report_blocks(rows)
        _report_index(rows,block) # Fail visibly on ambiguous selected runs.
        inputs=Set(_report_input(r) for r in rows if r["block"]==block)
        for setting in REPORT_SETTINGS
            selected=filter(r->r["block"]==block && r["setting"]==setting,rows)
            failures=Dict{String,Int}()
            for row in selected
                _report_success(row) && continue
                status=String(row["status"])
                failures[status]=get(failures,status,0)+1
            end
            applicable=setting in applicable_settings(block)
            push!(result,Dict("block"=>block,"setting"=>setting,"applicable"=>applicable,
                "total"=>length(selected),"success"=>count(_report_success,selected),
                "failures"=>failures,"missing_runs"=>applicable ? length(inputs)-length(selected) : 0))
        end
    end
    result
end

"""Successful-work medians retain each metric's actual availability denominator."""
function report_work(rows)
    result=Dict{String,Any}[]
    for outcome in report_outcomes(rows)
        selected=filter(r->r["block"]==outcome["block"] && r["setting"]==outcome["setting"] && _report_success(r),rows)
        for metric in REPORT_METRICS
            values=filter(_report_valid,[_report_metric(r,metric) for r in selected])
            push!(result,Dict("block"=>outcome["block"],"setting"=>outcome["setting"],
                "applicable"=>outcome["applicable"],"metric"=>metric,
                "success"=>outcome["success"],"failed"=>sum(Base.values(outcome["failures"]);init=0),
                "missing_runs"=>outcome["missing_runs"],"n_used"=>length(values),
                "missing_success"=>length(selected)-length(values),"median"=>_report_median(values)))
        end
    end
    result
end

"""Competitor / ours on joint successes, without inventing ratios at a zero denominator."""
function report_savings(rows)
    result=Dict{String,Any}[]
    for block in _report_blocks(rows)
        index=_report_index(rows,block)
        inputs=sort!(collect(Set(_report_input(r) for r in rows if r["block"]==block)))
        for (ours,competitor) in REPORT_PAIRS, metric in ("g_evals","model_solves","primary_seconds")
            ratios=Float64[]; failed=absent=missing_metric=zero=joint=0
            for (instance,start) in inputs
                a=get(index,(instance,start,ours),nothing); b=get(index,(instance,start,competitor),nothing)
                if a===nothing || b===nothing
                    absent+=1
                elseif !_report_success(a) || !_report_success(b)
                    failed+=1
                else
                    joint+=1; denominator=_report_metric(a,metric); numerator=_report_metric(b,metric)
                    if !_report_valid(denominator) || !_report_valid(numerator)
                        missing_metric+=1
                    elseif denominator==0
                        zero+=1
                    else
                        push!(ratios,numerator/denominator)
                    end
                end
            end
            push!(result,Dict("block"=>block,"ours"=>ours,"competitor"=>competitor,"metric"=>metric,
                "total_pairs"=>length(inputs),"joint_success"=>joint,"excluded_failed"=>failed,
                "excluded_missing_run"=>absent,"missing_metric"=>missing_metric,
                "zero_denominator"=>zero,"n_used"=>length(ratios),"median"=>_report_median(ratios)))
        end
    end
    result
end

"""Dolan–Moré ratios; every input remains in the denominator, including all failures."""
function report_profile(rows,block,metric;settings=applicable_settings(block))
    settings=[s for s in settings if s in applicable_settings(block)]
    index=_report_index(rows,block)
    inputs=sort!(collect(Set(_report_input(r) for r in rows if r["block"]==block)))
    _profile_from_index(index,inputs,settings,block,metric)
end

function _profile_from_index(index,inputs,settings,block,metric)
    ratios=Dict(s=>Float64[] for s in settings)
    failures=Dict(s=>0 for s in settings); unavailable=Dict(s=>0 for s in settings)
    all_failed=zero_best=0
    for (instance,start) in inputs
        costs=Dict{String,Float64}()
        successful=0
        for setting in settings
            row=get(index,(instance,start,setting),nothing)
            if row===nothing || !_report_success(row)
                failures[setting]+=1
            else
                successful+=1; value=_report_metric(row,metric)
                if _report_valid(value)
                    costs[setting]=Float64(value)
                else
                    unavailable[setting]+=1
                end
            end
        end
        successful==0 && (all_failed+=1)
        best=isempty(costs) ? Inf : minimum(values(costs))
        best==0 && (zero_best+=1)
        for setting in settings
            cost=get(costs,setting,Inf)
            ratio=!isfinite(cost) ? Inf : best==0 ? (cost==0 ? 1.0 : Inf) : cost/best
            push!(ratios[setting],ratio)
        end
    end
    Dict("block"=>block,"metric"=>metric,"settings"=>settings,"input_count"=>length(inputs),
        "inputs"=>[collect(i) for i in inputs],"ratios"=>ratios,"failures_or_absent"=>failures,
        "missing_success_cost"=>unavailable,"all_failed_inputs"=>all_failed,"zero_best_inputs"=>zero_best,
        "zero_convention"=>"Successful zero costs tie at ratio 1; positive cost versus a zero best has ratio Inf. Failures and missing costs have ratio Inf.")
end

function profile_curve(profile,setting)
    ratios=profile["ratios"][setting]
    x=sort!(unique([1.0;filter(isfinite,ratios)]))
    denominator=profile["input_count"]
    y=[denominator==0 ? 0.0 : count(r->r<=t,ratios)/denominator for t in x]
    x,y
end

"""Per-run running minima; missing observations make gaps and paths are never extended."""
function rate_series(traces)
    result=Dict{String,Any}[]
    for id in sort!(unique(r["run_id"] for r in traces))
        selected=sort!(filter(r->r["run_id"]==id,traces);by=r->(r["k"],r["sequence"]))
        firstrow=first(selected)
        curve=Dict{String,Any}(key=>get(firstrow,key,nothing) for key in
            ("run_id","block","instance_key","start_id","setting","parameters"))
        curve["k"]=[r["k"] for r in selected]
        for (target,source) in (("native_upper","native_upper"),("common_upper","reference_upper"),
                ("direction_norm_upper","vnorm_upper"))
            running=Inf; path=Union{Nothing,Float64}[]
            for row in selected
                # The importer converts the exact source bound before rounding to Float64.
                value=get(row,source,nothing)
                if target=="direction_norm_upper" && get(row,"status",nothing)!="accepted"
                    value=nothing
                end
                if _report_valid(value)
                    running=min(running,Float64(value)); push!(path,running)
                else
                    push!(path,nothing)
                end
            end
            curve[target]=path
        end
        curve["rate_assumption_applicable"]=lowercase(firstrow["block"])!="c1"
        push!(result,curve)
    end
    result
end
