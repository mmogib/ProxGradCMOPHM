# Profile populations, paired costs and front measures for Problems 1–4.

function _paper_presentation_inputs(rows,inventory)
    panel=filter(r->!_paper_scalar(r) && !_paper_two_minimizer(r) && r["initialization"]=="G0",rows)
    catalog=isnothing(inventory) ? panel : filter(r->!_paper_two_minimizer(r) &&
        (r["problem"]!="P1" || r["start_id"]<=100),inventory)
    index=Dict{Any,Any}()
    for row in panel
        setting=row["setting"]
        _paper_eligible(row,setting) || error("Inapplicable setting $setting on $(_paper_group(row))")
        key=(_paper_input(row)...,setting)
        haskey(index,key) && error("Duplicate paper observation: $key")
        index[key]=row
    end
    (;panel,catalog,index)
end

_paper_comparison_settings(settings) = filter(s->
    s in ("explicit_n3_fixed","explicit_n3_spectral") ||
    !(startswith(s,"explicit_") || startswith(s,"objective_") || startswith(s,"parameter_")),settings)

"""Recompute each cost profile using only the methods displayed in that population."""
function paper_presentation_profiles(rows;inventory=nothing)
    (;catalog,index)=_paper_presentation_inputs(rows,inventory)
    comparison=Dict{String,Any}[];variants=Dict{String,Any}[]
    for group in PAPER_GROUPS
        inputs=sort!(unique(_paper_input(r) for r in catalog if _paper_group(r)==group))
        isempty(inputs) && continue
        label=group=="P4" ? "P4 (local threshold)" : group
        populations=group=="P3" ? [
            ("P3 common",inputs,REPORT_SETTINGS),
            ("P3 compact B",sort!(unique(_paper_input(r) for r in catalog if
                _paper_group(r)==group && _paper_eligible(r,"cg_armijo"))),
                [REPORT_SETTINGS;"cg_armijo";"cg_nonmonotone"]),
            ("P3 finite DC",sort!(unique(_paper_input(r) for r in catalog if
                _paper_group(r)==group && _paper_eligible(r,"bento_subgradient"))),
                [REPORT_SETTINGS;"bento_subgradient"])] : [(label,inputs,_paper_settings(group))]
        for (population_label,population,settings) in populations,metric in PAPER_PROFILE_COSTS
            isempty(population) && continue
            displayed=_paper_comparison_settings(settings)
            profile=_profile_from_index(index,population,displayed,population_label,metric)
            profile["group"]=population_label;profile["problem_group"]=group
            push!(comparison,profile)
        end
        for metric in PAPER_PROFILE_COSTS
            profile=_profile_from_index(index,inputs,PAPER_OURS,label,metric)
            profile["group"]=label;profile["problem_group"]=group
            push!(variants,profile)
        end
    end
    Dict("comparison_profiles"=>comparison,"variant_profiles"=>variants)
end

const PAPER_FAILURE_CAUSES = (
    "fail_time"=>"run_time", "fail_inner_time"=>"inner_time",
    "fail_maxit"=>"outer_iterations", "fail_maxsolves"=>"model_solves",
    "fail_inner_certificate"=>"certificate", "fail_inner_evaluations"=>"inner_evaluations")

"""Map recorded failure statuses without changing outcome eligibility denominators."""
function paper_failures(outcomes)
    mapping=Dict(PAPER_FAILURE_CAUSES)
    result=Dict{String,Any}[]
    for row in outcomes
        counts=Dict(column=>0 for (_,column) in PAPER_FAILURE_CAUSES)
        for (status,count) in row["statuses"]
            if status in ("success","local_threshold_met")
                continue
            end
            haskey(mapping,status) || throw(ArgumentError("Unmapped paper failure status: $status"))
            counts[mapping[status]]+=count
        end
        push!(result,merge(Dict{String,Any}(row),Dict{String,Any}(counts),
            Dict("failures"=>counts,"failed"=>sum(values(counts)))))
    end
    result
end

"""Composite acceptance N3 / Algorithm 1 N3 on the reported P2 support-function starts.

Both beta rules use the complete robust G0 catalog. Paired cost summaries retain
the existing exclusions, while each method's successes, failure statuses and
missing observations are counted independently over that same catalog.
"""
function paper_support_comparisons(rows;inventory=nothing)
    support=r->r["problem"]=="P2" && r["block"]=="robust" &&
        get(r,"initialization","G0")=="G0"
    panel=filter(r->support(r) && !_paper_scalar(r),rows)
    catalog=isnothing(inventory) ? panel : filter(support,inventory)
    isempty(catalog) && return Dict{String,Any}[]
    stats=paper_statistics(panel;inventory=catalog)
    outcomes=Dict(r["setting"]=>r for r in stats["outcomes"])
    result=Dict{String,Any}[]
    for rule in ("fixed","spectral")
        ours="explicit_n3_$rule";competitor="objective_n3_$rule"
        a=outcomes[ours];b=outcomes[competitor]
        savings=Dict(r["metric"]=>r for r in stats["savings"] if
            r["ours"]==ours && r["competitor"]==competitor)
        push!(result,Dict("beta_rule"=>rule,"eligible"=>a["eligible"],
            "ours"=>ours,"competitor"=>competitor,"g_ratio"=>savings["g_evals"],
            "time_ratio"=>savings["primary_seconds"],
            "ours_success"=>a["success"],"competitor_success"=>b["success"],
            "ours_failures"=>Dict(status=>count for (status,count) in a["statuses"] if status!="success"),
            "competitor_failures"=>Dict(status=>count for (status,count) in b["statuses"] if status!="success"),
            "ours_missing"=>a["missing"],"competitor_missing"=>b["missing"]))
    end
    result
end

function _paper_mechanism_total(rows,metric)
    values=[_report_metric(row,metric) for row in rows]
    missing=count(x->!_report_valid(x),values)
    (;total=missing>0 ? nothing : sum(values;init=0),missing)
end

"""N3 mechanism totals on precisely the corresponding g-cost savings cohort.

Missing mechanism observations leave the affected total unavailable; they never
silently remove a pair or replace an unrecorded counter with zero.
"""
function paper_mechanisms(rows;inventory=nothing)
    (;catalog,index)=_paper_presentation_inputs(rows,inventory)
    result=Dict{String,Any}[]
    pairs=filter(pair->startswith(last(pair),"objective"),REPORT_PAIRS)
    for group in PAPER_GROUPS
        inputs=sort!(unique(_paper_input(r) for r in catalog if _paper_group(r)==group))
        isempty(inputs) && continue
        for (ours,competitor) in pairs
            left=Any[];right=Any[]
            absent=failed=missing_cost=zero=joint=0
            for input in inputs
                a=get(index,(input...,ours),nothing);b=get(index,(input...,competitor),nothing)
                if isnothing(a) || isnothing(b)
                    absent+=1
                elseif !_report_success(a) || !_report_success(b)
                    failed+=1
                else
                    joint+=1
                    den=_report_metric(a,"g_evals");num=_report_metric(b,"g_evals")
                    if !_report_valid(den) || !_report_valid(num)
                        missing_cost+=1
                    elseif iszero(den)
                        zero+=1
                    else
                        push!(left,a);push!(right,b)
                    end
                end
            end
            for (setting,selected) in ((ours,left),(competitor,right))
                rejects=_paper_mechanism_total(selected,"rejected_trials")
                updates=_paper_mechanism_total(selected,"iterations")
                rejected_g=_paper_mechanism_total(selected,"g_evals_rejected_trials")
                ratio=isnothing(rejects.total) || isnothing(updates.total) || iszero(updates.total) ?
                    nothing : rejects.total/updates.total
                push!(result,Dict("group"=>group,"beta_rule"=>last(split(ours,'_')),
                    "setting"=>setting,"ours"=>ours,"competitor"=>competitor,
                    "eligible"=>length(inputs),"joint_success"=>joint,"n_used"=>length(selected),
                    "paired_count"=>length(selected),"excluded"=>length(inputs)-length(selected),
                    "missing_run"=>absent,"failed"=>failed,"missing_cost"=>missing_cost,
                    "zero_denominator"=>zero,"rejected_trials_total"=>rejects.total,
                    "iterations_total"=>updates.total,"rejected_trials_per_update"=>ratio,
                    "rejected_g_total"=>rejected_g.total,"missing_rejected_trials"=>rejects.missing,
                    "missing_iterations"=>updates.missing,"missing_rejected_g"=>rejected_g.missing))
            end
        end
    end
    result
end

function _paper_hypervolume_coordinate(x)
    x isa Real && isfinite(x) || throw(ArgumentError("Hypervolume coordinates must be finite real values"))
    Rational{BigInt}(x)
end

function _paper_hypervolume_points(points,m)
    m in (2,3) || throw(ArgumentError("Paper hypervolume supports exactly two or three objectives"))
    converted=Vector{Tuple}()
    for point in points
        length(point)==m || throw(ArgumentError("Inconsistent hypervolume objective dimension"))
        push!(converted,Tuple(_paper_hypervolume_coordinate(x) for x in point))
    end
    sort!(unique(converted))
end

function _paper_hypervolume_2d(points,reference)
    isempty(points) && return BigInt(0)//BigInt(1)
    volume=BigInt(0)//BigInt(1);best=reference[2]
    for point in sort!(unique(points))
        if point[2]<best
            volume+=(reference[1]-point[1])*(best-point[2])
            best=point[2]
        end
    end
    volume
end

"""Exact minimization-box union volume from stored binary coordinates.

Every Float64 is converted to its exact binary rational value. A point at or
beyond the reference on any axis contributes an empty box; boxes are never
clipped into artificial positive contributions.
"""
function paper_hypervolume(points,reference)
    m=length(reference)
    ref=Tuple(_paper_hypervolume_coordinate(x) for x in reference)
    exact=_paper_hypervolume_points(points,m)
    filter!(p->all(j->p[j]<ref[j],1:m),exact)
    m==2 && return _paper_hypervolume_2d(exact,ref)
    volume=BigInt(0)//BigInt(1)
    active=Tuple[]
    xs=sort!(unique(p[1] for p in exact))
    for (i,x) in enumerate(xs)
        append!(active,[(p[2],p[3]) for p in exact if p[1]==x])
        next_x=i<length(xs) ? xs[i+1] : ref[1]
        volume+=(next_x-x)*_paper_hypervolume_2d(active,(ref[2],ref[3]))
    end
    volume
end

"""Pooled nondominated nadir plus one tenth of each pooled front axis range.

The unit margin is used only on zero-range axes. The returned reference is
exact and independent of method labels, point order and duplicated endpoints.
"""
function paper_hypervolume_reference(sets)
    populations=sets isa AbstractDict ? values(sets) : sets
    points=[point for population in populations for point in population]
    isempty(points) && return Rational{BigInt}[]
    exact=_paper_hypervolume_points(points,length(first(points)))
    reference=_paper_reference([exact])
    map(1:length(first(exact))) do j
        lo,hi=extrema(p[j] for p in reference)
        hi+(hi==lo ? BigInt(1)//BigInt(1) : (hi-lo)/10)
    end
end

_paper_hypervolume_exact(x) = Dict("numerator"=>string(numerator(x)),"denominator"=>string(denominator(x)))

"""Hypervolume metadata from the supplied unmerged per-method front endpoints."""
function paper_front_hypervolumes(fronts)
    result=Dict{String,Any}()
    for (block,front) in fronts
        sets=Dict(setting=>data["raw_points"] for (setting,data) in front["settings"])
        reference=paper_hypervolume_reference(sets)
        settings=Dict{String,Any}()
        for (setting,points) in sets
            volume=isempty(reference) ? BigInt(0)//BigInt(1) : paper_hypervolume(points,reference)
            outside=isempty(reference) ? 0 : count(p->any(j->
                _paper_hypervolume_coordinate(p[j])>reference[j],eachindex(reference)),points)
            settings[setting]=Dict("value"=>Float64(volume),"exact"=>_paper_hypervolume_exact(volume),
                "outside_reference"=>outside)
        end
        result[block]=Dict("reference"=>Float64.(reference),
            "reference_exact"=>_paper_hypervolume_exact.(reference),"settings"=>settings)
    end
    result
end
