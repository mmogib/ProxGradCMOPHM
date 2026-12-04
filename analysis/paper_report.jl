# The consolidated multiobjective panel and the independent scalarization fronts.
const PAPER_EXTRA_SETTINGS = ["cg_armijo","cg_nonmonotone","tanabe_armijo","bello_explicit",
    "chen_average","peng_max","peng_average","zhao_gumo"]
const PAPER_SETTINGS = vcat(REPORT_SETTINGS,PAPER_EXTRA_SETTINGS)
const PAPER_OURS = filter(s->startswith(s,"explicit_"),REPORT_SETTINGS)
const PAPER_ALL_SETTINGS = [PAPER_SETTINGS;"bento_subgradient"]
const PAPER_PLANE_SETTINGS = [REPORT_SETTINGS;"cg_armijo";"cg_nonmonotone";"bento_subgradient"]
const PAPER_SPD_SETTINGS = [REPORT_SETTINGS;"cg_armijo";"cg_nonmonotone"]
const PAPER_GROUPS = ["P1","P2","P2-C1","P3","P4"]
const PAPER_FRONT_DIM = Dict("fds"=>3,"sd"=>2)
const PAPER_FRONT_RTOL = 1e-6
const PAPER_PROFILE_COSTS = ["primary_seconds","g_evals"]
const PAPER_WORK_METRICS = [REPORT_METRICS;"grad_evals";"assessment_solves";"model_calls";"model_inner_iters"]
const PAPER_PLANE_WORK_METRICS = ["radial_solves","radial_iterations","angular_cells",
    "model_component_evals","incumbent_evaluations","feasibility_refinements"]
const PAPER_SPD_WORK_METRICS = ["local_measure","spd_candidate_checks","spd_feasibility_rejections",
    "spd_warm_attempts","spd_warm_wins","spd_warm_ties","spd_warm_halvings","spd_native_calls",
    "spd_model_component_evals","spd_constraint_evals","spd_rounding_moves",
    "spd_largest_box_violation","spd_largest_rounding_move"]
const PAPER_G_SETTINGS = ["explicit_n$(n)_$(rule)" for rule in ("fixed","spectral") for n in (0,3)]

_paper_group(r) = r["problem"]=="P2" && r["block"]=="c1" ? "P2-C1" : r["problem"]
_paper_settings(group) = group=="P1" ? PAPER_SETTINGS : group=="P3" ? PAPER_PLANE_SETTINGS :
    group=="P4" ? PAPER_SPD_SETTINGS :
    applicable_settings(group=="P2-C1" ? "c1" : "main")
_paper_scalar(r) = r["method"]=="scalarization"
_paper_two_minimizer(r) = r["problem"]=="P3" && r["block"]=="two_minimizer"
function _paper_eligible(r,setting)
    setting in _paper_settings(_paper_group(r)) || return false
    r["problem"]!="P3" && return true
    _paper_two_minimizer(r) && return false
    pattern=first(split(r["block"],'_'))
    startswith(setting,"cg_") && return occursin('b',pattern)
    setting=="bento_subgradient" && return pattern=="dc"
    true
end
# Qualify the instance with its problem before pooling; the database schema scopes
# instance keys by problem, and a shared numeric start index is local to an instance.
_paper_input(r) = ((String(r["problem"]),String(r["instance_key"])),Int(r["start_id"]))

"""Read scientific columns only. Independent scalarization starts have indices above 100."""
function paper_data(db)
    registered=query_rows(db,"SELECT setting_key,parameters_json FROM settings WHERE setting_key LIKE '%__spd_sqpgs_v1'")
    selected=Dict{String,String}()
    for setting in registered
        params=JSON.parse(setting["parameters_json"])
        base=get(params,"base_setting",nothing)
        base in PAPER_SPD_SETTINGS && setting["setting_key"]==base*"__spd_sqpgs_v1" &&
            get(params,"oracle",nothing)=="sqpgs" && get(params,"oracle_version",nothing)=="1.0.0" ||
            error("Invalid registered P4 SQP-GS setting")
        selected[setting["setting_key"]]=base
    end
    inventory=query_rows(db,"""SELECT i.problem,i.instance_key,i.block,i.parameters_json,
        s.source_start_id AS start_id FROM instances i JOIN starts s USING(instance_id)
        WHERE i.problem IN ('P1','P2','P3','P4') ORDER BY i.problem,i.block,i.instance_key,start_id""")
    for r in inventory
        r["parameters"]=JSON.parse(pop!(r,"parameters_json"))
    end
    rows=query_rows(db,"""SELECT r.run_id,i.problem,i.instance_key,i.block,s.source_start_id AS start_id,
        t.setting_key AS setting,coalesce(json_extract(t.parameters_json,'\$.base_setting'),t.setting_key) AS base_setting,
        t.method,t.initialization,r.status,r.iterations,r.model_solves,
        r.primary_seconds,r.inclusive_seconds,r.process_cpu_seconds,r.counters_json,r.times_json,
        CASE WHEN i.problem='P1' THEN r.final_f_json END AS final_f_json
        FROM runs r JOIN instances i USING(instance_id) JOIN starts s USING(start_id)
        JOIN settings t USING(setting_id) WHERE i.problem IN ('P1','P2','P3','P4')
        ORDER BY i.problem,i.block,i.instance_key,s.source_start_id,t.setting_key""")
    # Apply the registered SQP-GS settings consistently to every P4 report view.
    if !isempty(selected)
        filter!(r->r["problem"]!="P4" || haskey(selected,r["setting"]),rows)
        for r in rows
            r["problem"]=="P4" || continue
            r["stored_setting"]=r["setting"]
            r["setting"]=selected[r["setting"]]
        end
    end
    for r in rows
        r["counters"]=JSON.parse(pop!(r,"counters_json"))
        r["times"]=JSON.parse(pop!(r,"times_json"))
        final=pop!(r,"final_f_json")
        r["final_f"]=isnothing(final) ? nothing : JSON.parse(final)
        # Map equivalent stored counter names to the common report metrics.
        for (canonical,alias) in (("f_evals_scalar","f_evals"),("g_evals_accepted_trials","g_evals_accepted"),
                ("g_evals_rejected_trials","g_evals_rejected"),("model_inner_iters","inner_iters"))
            c=r["counters"]
            !haskey(c,canonical) && haskey(c,alias) && (c[canonical]=c[alias])
        end
    end
    local_index=Dict{Any,Any}()
    if query_one(db,"SELECT name FROM sqlite_master WHERE type='table' AND name='local_results'")!==nothing
        for r in query_rows(db,"SELECT * FROM local_results")
            local_index[r["run_id"]]=r
        end
    end
    for r in rows
        r["problem"]=="P4" || continue
        r["status"]=="success" && error("P4 completion must be explicitly labelled local")
        localrow=get(local_index,r["run_id"],nothing)
        localrow===nothing && error("Missing local SPD observation")
        r["local_measure"]=localrow["measure"]
        r["local_source"]=localrow["source"]
        a=localrow["box_activity_json"]
        r["box_activity"]=a===nothing ? nothing : JSON.parse(a)
        if r["status"]=="local_threshold_met"
            v=r["local_measure"]
            _report_valid(v) && v<=1e-6 || error("Invalid stored local threshold value")
        end
    end
    Dict("inventory"=>inventory,"runs"=>rows,"traces"=>trace_rows(db),"paths"=>paper_paths(db),
        "p4_selection"=>Dict("oracle"=>isempty(selected) ? "cobyla" : "sqpgs",
            "oracle_version"=>"1.0.0","registered_settings"=>sort!(collect(keys(selected))),
            "scope"=>"local beta-one threshold only; not certified"))
end

function paper_paths(db)
    query_one(db,"SELECT name FROM sqlite_master WHERE type='table' AND name='paths'")===nothing && return Any[]
    rows=query_rows(db,"""SELECT r.run_id,r.iterations,r.status,r.counters_json,t.setting_key,t.control,t.selection_json,
        h.k,h.point_json FROM paths h JOIN runs r USING(run_id) JOIN instances i USING(instance_id)
        JOIN settings t USING(setting_id) WHERE i.problem='P3' AND i.block='two_minimizer'
        ORDER BY r.run_id,h.k""")
    paths=Dict{String,Any}[]
    identities=Dict{Any,Int}()
    for id in unique(r["run_id"] for r in rows)
        selected=filter(r->r["run_id"]==id,rows); row=first(selected)
        [r["k"] for r in selected]==collect(0:row["iterations"]) || error("Incomplete two-minimizer path $id")
        points=map(selected) do r
            setprecision(BigFloat,256) do
                x=BigFloat.(exact_number.(JSON.parse(r["point_json"])))
                Float64.(x/(sqrt(1+sum(abs2,x))+1))
            end
        end
        exact_path=Tuple(Tuple(exact_number.(JSON.parse(r["point_json"]))) for r in selected)
        identity=get!(identities,exact_path,length(identities)+1)
        push!(paths,Dict("run_id"=>id,"setting"=>row["setting_key"],"control"=>row["control"],
            "selection"=>JSON.parse(row["selection_json"])["selection"],"status"=>row["status"],
            "iterations"=>row["iterations"],"raw_path_identity"=>identity,
            "rejected_trials"=>get(JSON.parse(row["counters_json"]),"rejected_trials",nothing),
            "disk_points"=>points))
    end
    paths
end

function _paper_summary(values)
    usable=Float64[x for x in values if _report_valid(x)]
    Dict("n_used"=>length(usable),"mean"=>isempty(usable) ? nothing : mean(usable),
        "median"=>_report_median(usable))
end

"""Reduce coincident controls to two saved paths and check the overshoot evidence."""
function paper_witness_view(paths)
    representatives=Dict{String,Any}[]
    for side in ("negative","positive")
        group=sort!(filter(p->p["selection"]==side,paths);by=p->p["control"])
        length(group)==4 && getindex.(group,"control")==["N0","N1","N2","N3"] ||
            throw(ArgumentError("F4 requires four controls in each selection"))
        firstpath=first(group)
        all(p->p["raw_path_identity"]==firstpath["raw_path_identity"] && p["disk_points"]==firstpath["disk_points"] &&
            p["iterations"]==firstpath["iterations"] && p["rejected_trials"]==firstpath["rejected_trials"],group) ||
            throw(ArgumentError("The saved controls do not coincide; two-path F4 would hide differences"))
        push!(representatives,firstpath)
    end
    iterations=unique(p["iterations"] for p in representatives)
    rejected=unique(p["rejected_trials"] for p in representatives)
    # This is the adopted analytic description of the initial two minimizers,
    # not a new numerical model solve. It identifies the accepted first fraction.
    lo,hi=1.,4.;target=inv(3tanh(1.))
    for _ in 1:70
        r=(lo+hi)/2
        coth(r)/r-inv(sinh(r)^2)>target ? (lo=r) : (hi=r)
    end
    rstar=(lo+hi)/2
    fractions=Any[];crossings=Int[];onboundary=Bool[]
    for p in representatives
        xy=p["disk_points"]
        if length(xy)<2
            push!(fractions,nothing);push!(onboundary,false);push!(crossings,0);continue
        end
        push!(fractions,2atanh(hypot(xy[2]...))/rstar)
        function boundary(q)
            u,v=q
            abs(2u/(1+u*u+v*v)-tanh(1.))<=1e-7
        end
        first_boundary=findfirst(boundary,xy)
        if isnothing(first_boundary)
            push!(onboundary,false);push!(crossings,0);continue
        end
        arc=xy[first_boundary:end]
        push!(onboundary,all(boundary,arc))
        push!(crossings,count(i->arc[i-1][2]*arc[i][2]<0,2:length(arc)))
    end
    half=all(t->t isa Real && abs(t-.5)<=1e-7,fractions)
    # G0 starts every trial at one, and the sole halving is the first step.
    full_after=length(rejected)==1 && only(rejected)==1 && half
    overshoot=full_after && all(onboundary) && minimum(crossings)>1
    evidence=Dict("controls_coincide"=>true,"iterations"=>length(iterations)==1 ? only(iterations) : nothing,
        "rejected_trials"=>length(rejected)==1 ? only(rejected) : nothing,
        "first_step_fractions"=>fractions,"unit_steps_after_first"=>full_after,
        "boundary_crossings"=>crossings,"overshoot_verified"=>overshoot,
        "limiting_tangent_curvatures"=>[2coth(2.),1.5coth(1.)])
    (;paths=representatives,evidence)
end

function paper_spd_activity(rows)
    result=Dict{String,Any}[]
    selected=filter(r->r["problem"]=="P4",rows)
    for block in sort!(unique(r["block"] for r in selected))
        group=filter(r->r["block"]==block,selected)
        usable=filter(r->get(r,"box_activity",nothing)!==nothing,group)
        lower(r)=r["box_activity"]["lower_active"]
        upper(r)=r["box_activity"]["upper_active"]
        push!(result,Dict("variant"=>block,"runs"=>length(group),"observed"=>length(usable),
            "local_threshold_met"=>count(_report_success,group),"lower_active"=>count(lower,usable),
            "upper_active"=>count(upper,usable),"either_active"=>count(r->lower(r)||upper(r),usable),
            "both_active"=>count(r->lower(r)&&upper(r),usable),"activity_tolerance"=>1e-6))
    end
    result
end

function paper_spd_solver_statistics(rows)
    selected=filter(r->r["problem"]=="P4",rows)
    result=Dict{String,Any}[]
    for (block,setting) in sort!(unique((r["block"],r["setting"]) for r in selected))
        group=filter(r->r["block"]==block && r["setting"]==setting,selected)
        names=sort!(unique(k for r in group for k in keys(r["counters"]) if startswith(k,"spd_")))
        totals=Dict(k=>sum(get(r["counters"],k,0) for r in group) for k in names)
        maxima=Dict(k=>begin
            values=[r["times"][k] for r in group if get(r["times"],k,nothing) isa Real]
            isempty(values) ? nothing : maximum(values)
        end for k in ("spd_largest_box_violation","spd_largest_rounding_move"))
        push!(result,Dict("variant"=>block,"setting"=>setting,"runs"=>length(group),"counters"=>totals,
            "maxima"=>maxima))
    end
    result
end

function _paper_savings(index,inputs,group)
    rows=Dict{String,Any}[]
    for (ours,other) in REPORT_PAIRS
        metrics=startswith(other,"objective") ? ("g_evals","primary_seconds") : ("model_solves","primary_seconds")
        for metric in metrics
            ratios=Float64[]; absent=failed=missing_cost=zero=0
            for input in inputs
                a=get(index,(input...,ours),nothing); b=get(index,(input...,other),nothing)
                if isnothing(a) || isnothing(b)
                    absent+=1
                elseif !_report_success(a) || !_report_success(b)
                    failed+=1
                else
                    den=_report_metric(a,metric); num=_report_metric(b,metric)
                    if !_report_valid(num) || !_report_valid(den)
                        missing_cost+=1
                    elseif iszero(den)
                        zero+=1
                    else
                        push!(ratios,num/den)
                    end
                end
            end
            geo=isempty(ratios) ? nothing : any(iszero,ratios) ? 0.0 : exp(mean(log,ratios))
            push!(rows,Dict("group"=>group,"ours"=>ours,"competitor"=>other,"metric"=>metric,
                "eligible"=>length(inputs),"n_used"=>length(ratios),"excluded"=>length(inputs)-length(ratios),
                "missing_run"=>absent,"failed"=>failed,"missing_cost"=>missing_cost,"zero_denominator"=>zero,
                "geomean"=>geo,"median"=>_report_median(ratios)))
        end
    end
    rows
end

"""Use the start catalog for denominators, including inputs with no completed method."""
function paper_statistics(rows; inventory=nothing)
    panel=filter(r->!_paper_scalar(r) && !_paper_two_minimizer(r) && r["initialization"]=="G0",rows)
    catalog=isnothing(inventory) ? panel : filter(r->!_paper_two_minimizer(r) &&
        (r["problem"]!="P1" || r["start_id"]<=100),inventory)
    index=Dict{Tuple{Tuple{String,String},Int,String},Any}()
    for row in panel
        setting=row["setting"]
        _paper_eligible(row,setting) || error("Inapplicable setting $setting on $(_paper_group(row))")
        key=(_paper_input(row)...,setting)
        haskey(index,key) && error("Duplicate paper observation: $key")
        index[key]=row
    end
    outcomes=Dict{String,Any}[]; work=Dict{String,Any}[]; savings=Dict{String,Any}[]
    profiles=Dict{String,Any}[]; pooled=Dict{String,Any}[]
    for group in PAPER_GROUPS
        inputs=sort!(unique(_paper_input(r) for r in catalog if _paper_group(r)==group))
        isempty(inputs) && continue
        settings=_paper_settings(group)
        for setting in settings
            eligible=sort!(unique(_paper_input(r) for r in catalog if _paper_group(r)==group && _paper_eligible(r,setting)))
            selected=[index[(input...,setting)] for input in eligible if haskey(index,(input...,setting))]
            success=filter(_report_success,selected)
            statuses=Dict{String,Int}()
            for r in selected
                statuses[r["status"]]=get(statuses,r["status"],0)+1
            end
            push!(outcomes,Dict("group"=>group,"setting"=>setting,"eligible"=>length(eligible),
                "observed"=>length(selected),"success"=>length(success),"missing"=>length(eligible)-length(selected),
                "statuses"=>statuses))
            metrics=group=="P3" ? [PAPER_WORK_METRICS;PAPER_PLANE_WORK_METRICS] :
                group=="P4" ? [PAPER_WORK_METRICS;PAPER_SPD_WORK_METRICS] : PAPER_WORK_METRICS
            for metric in metrics
                summary=_paper_summary(_report_metric(r,metric) for r in success)
                push!(work,merge(summary,Dict("group"=>group,"setting"=>setting,"metric"=>metric,
                    "success"=>length(success))))
            end
        end
        append!(savings,_paper_savings(index,inputs,group))
        populations=group=="P3" ? [("P3 common",inputs,REPORT_SETTINGS),
            ("P3 compact B",sort!(unique(_paper_input(r) for r in catalog if r["problem"]=="P3" && _paper_eligible(r,"cg_armijo"))),
                [REPORT_SETTINGS;"cg_armijo";"cg_nonmonotone"]),
            ("P3 finite DC",sort!(unique(_paper_input(r) for r in catalog if r["problem"]=="P3" && _paper_eligible(r,"bento_subgradient"))),
                [REPORT_SETTINGS;"bento_subgradient"])] : [(group=="P4" ? "P4 (local threshold)" : group,inputs,settings)]
        for (label,population,eligible_settings) in populations,metric in PAPER_PROFILE_COSTS
            isempty(population) && continue
            p=_profile_from_index(index,population,eligible_settings,label,metric); p["group"]=label
            push!(profiles,p)
        end
    end
    allinputs=sort!(unique(_paper_input(r) for r in catalog))
    for metric in PAPER_PROFILE_COSTS
        p=_profile_from_index(index,allinputs,PAPER_OURS,"Input-weighted pool",metric)
        p["group"]="Input-weighted pool"; push!(pooled,p)
    end
    Dict("outcomes"=>outcomes,"work"=>work,"savings"=>savings,"profiles"=>profiles,"pooled_profiles"=>pooled)
end

function _paper_reference(sets)
    points=sort!(unique(p for front in sets for p in front))
    # Lexicographic order puts every possible strict dominator before its target.
    reference=eltype(points)[]
    for p in points
        any(q->all(j->q[j]<=p[j],eachindex(p)),reference) || push!(reference,p)
    end
    reference
end

paper_front_close(p,q;rtol=PAPER_FRONT_RTOL)=all(j->
    abs(p[j]-q[j])<=rtol*max(abs(p[j]),abs(q[j])),eachindex(p))

"""Global, label-independent complete-link groups in a fixed lexicographic order.

Every group is represented by its first observed point. A near-neighbor chain
cannot merge endpoints that violate the coordinatewise relative tolerance.
"""
function paper_merge_points(sets;rtol=PAPER_FRONT_RTOL)
    isfinite(rtol) && 0<rtol<1 || throw(ArgumentError("invalid front tolerance"))
    points=sort!(unique([p for set in values(sets) for p in set]))
    T=eltype(points)
    groups=Vector{T}[]
    mapping=Dict{T,T}()
    for p in points
        index=findfirst(group->all(q->paper_front_close(p,q;rtol),group),groups)
        if isnothing(index)
            push!(groups,[p])
            mapping[p]=p
        else
            mapping[p]=first(groups[index])
            push!(groups[index],p)
        end
    end
    (;groups,mapping)
end

"""Custódio et al. (SIAM J. Optim., 2011), §§5.3.2–3, (5.1)–(5.2).

Use raw component units. Add both empirical reference extrema to the setting's
coordinates before sorting. The first and last adjacent gaps are the boundary
gaps, even when a returned endpoint lies beyond a reference extreme.
"""
function _paper_front_metrics(points,reference,m)
    isempty(points) && return (nothing,nothing,nothing)
    purity=length(intersect(points,reference))/length(points)
    gamma=0.0; deltas=Float64[]
    for j in 1:m
        lo,hi=extrema(p[j] for p in reference)
        coords=[p[j] for p in points]
        push!(coords,lo,hi)
        gaps=diff(sort!(coords))
        gamma=max(gamma,maximum(gaps))
        interior=@view gaps[2:end-1]
        denom=sum(gaps)
        if !isempty(interior) && denom>0
            avg=mean(interior)
            push!(deltas,(first(gaps)+last(gaps)+sum(d->abs(d-avg),interior))/denom)
        end
    end
    purity,gamma,length(deltas)==m ? maximum(deltas) : nothing
end

"""A common front-focused view, with every out-of-view endpoint counted."""
function paper_front_view(front,settings)
    reference=front["reference"]
    isempty(reference) && throw(ArgumentError("an empirical front is required"))
    ranges=map(1:2) do j
        lo,hi=extrema(p[j] for p in reference)
        padding=.05*(hi>lo ? hi-lo : max(1,abs(lo)))
        (lo-padding,hi+padding)
    end
    limits=(ranges[1]...,ranges[2]...)
    outside=Dict(s=>count(p->!(limits[1]<=p[1]<=limits[2] && limits[3]<=p[2]<=limits[4]),
        front["settings"][s]["points"]) for s in settings)
    (;limits,outside)
end

function paper_fronts(rows)
    result=Dict{String,Any}()
    for (block,m) in PAPER_FRONT_DIM
        selected=filter(r->r["problem"]=="P1" && r["block"]==block,rows)
        settings=[PAPER_SETTINGS;"scalarization"]
        endpoints=Dict(s=>NTuple{m,Float64}[] for s in settings)
        counts=Dict(s=>0 for s in settings); successes=copy(counts); capped=copy(counts)
        allendpoints=Dict(s=>NTuple{m,Float64}[] for s in settings)
        for row in selected
            s=_paper_scalar(row) ? "scalarization" : row["setting"]
            counts[s]+=1
            successful=_report_success(row)
            successes[s]+=successful
            f=row["final_f"]
            isnothing(f) && continue
            valid=f isa AbstractVector && length(f)==m && all(x->x isa Real && isfinite(x),f)
            if !successful
                if valid
                    push!(allendpoints[s],Tuple(Float64.(f)))
                    capped[s]+=1
                end
                continue
            end
            valid ||
                error("Invalid $block endpoint for $s, start $(row["start_id"])")
            push!(endpoints[s],Tuple(Float64.(f)))
            push!(allendpoints[s],Tuple(Float64.(f)))
        end
        rawsets=Dict(s=>sort!(unique(points)) for (s,points) in endpoints)
        rawreference=_paper_reference(values(rawsets))
        merged=paper_merge_points(rawsets)
        sets=Dict(s=>sort!(unique(merged.mapping[p] for p in points)) for (s,points) in rawsets)
        reference=_paper_reference(values(sets))
        fronts=Dict{String,Any}()
        for s in settings
            points=sets[s]
            purity,gamma,delta=_paper_front_metrics(points,reference,m)
            raw_purity,raw_gamma,raw_delta=_paper_front_metrics(rawsets[s],rawreference,m)
            before_unique=length(unique(allendpoints[s]))
            fronts[s]=Dict("runs"=>counts[s],"success"=>successes[s],
                "available"=>length(endpoints[s]),"unique"=>length(points),
                "raw_unique"=>length(rawsets[s]),"raw_points"=>collect.(rawsets[s]),
                "raw_purity"=>raw_purity,"raw_gamma"=>raw_gamma,"raw_delta"=>raw_delta,
                "available_from_failures"=>0,"excluded_failed_runs"=>counts[s]-successes[s],
                "excluded_failed_endpoints"=>capped[s],"raw_unique_before_success_filter"=>before_unique,
                "removed_raw_unique"=>before_unique-length(rawsets[s]),
                "missing"=>successes[s]-length(endpoints[s]),
                "purity"=>purity,"gamma"=>gamma,"delta"=>delta,"points"=>collect.(points))
        end
        result[block]=Dict("reference"=>collect.(reference),"settings"=>fronts,
            "raw_reference"=>collect.(rawreference),"relative_tolerance"=>PAPER_FRONT_RTOL,
            "group_count"=>length(merged.groups),"endpoint_scope"=>"successful runs only")
    end
    result
end

"""Choose lexicographically first complete available history in each preselected P2 block."""
function paper_rates(traces)
    curves=rate_series(traces)
    terminal=Set(r["run_id"] for r in traces if r["status"]=="terminal")
    selected=Dict{String,Any}[]
    for block in ("main","c1")
        candidates=filter(curves) do c
            c["block"]==block || return false
            c["k"]==collect(0:length(c["k"])-1) || return false
            common=c["common_upper"]; norms=c["direction_norm_upper"]
            # A terminal certificate has no accepted next direction.
            n=c["run_id"] in terminal && last(norms)===nothing ? length(norms)-1 : length(norms)
            n>0 && all(x->_report_valid(x) && x>0,common) &&
                all(x->_report_valid(x) && x>0,view(norms,1:n))
        end
        isempty(candidates) && continue
        sort!(candidates;by=c->(c["instance_key"],c["start_id"],c["setting"],c["run_id"]))
        push!(selected,first(candidates))
    end
    selected
end

function paper_inventory(inventory,rows)
    result=Dict{String,Any}[]
    for (problem,block) in sort!(unique((r["problem"],r["block"]) for r in inventory))
        inputs=filter(r->r["problem"]==problem && r["block"]==block,inventory)
        observations=filter(r->r["problem"]==problem && r["block"]==block &&
            get(r,"initialization","G0")=="G0",rows)
        weights=count(r->problem=="P1" && r["start_id"]>100,inputs)
        sizes=Dict{String,Any}()
        for key in ("n","d","q","m","h")
            vals=sort!(unique(r["parameters"][key] for r in inputs if haskey(r["parameters"],key)))
            isempty(vals) || (sizes[key]=vals)
        end
        push!(result,Dict("problem"=>problem,"block"=>block,"sizes"=>sizes,
            "instances"=>length(unique(r["instance_key"] for r in inputs)),
            "starts"=>length(inputs)-weights,"weight_starts"=>weights,
            "multiobjective_runs"=>count(r->!_paper_scalar(r),observations),
            "scalarization_runs"=>count(_paper_scalar,observations)))
    end
    result
end

"""Count active faces once per stored instance and indicator objective."""
function paper_plane_activity(inventory)
    seen=Set{String}();rows=Dict{String,Any}[]
    for r in inventory
        r["problem"]=="P3" && !_paper_two_minimizer(r) || continue
        key=r["instance_key"];key in seen && continue;push!(seen,key)
        params=r["parameters"]
        for check in get(params,"projection_checks",Any[])
            pattern=params["pattern"];own=check["objective"]
            active=Int.(check["active"])
            push!(rows,Dict("instance_key"=>key,"block"=>r["block"],"objective"=>own,
                "own_type"=>string(pattern[own]),"active"=>active,
                "active_types"=>[string(pattern[i]) for i in active],"own_active"=>own in active))
        end
    end
    rows
end

function paper_initializations(inventory,rows)
    result=Dict{String,Any}[]
    index=Dict{Any,Any}()
    for r in rows
        base=get(r,"base_setting",r["setting"])
        r["problem"]=="P2" && r["block"] in ("main","cauchy") &&
            base in PAPER_G_SETTINGS && r["initialization"] in ("G0","G1","G2") || continue
        key=(_paper_input(r),base,r["initialization"])
        haskey(index,key) && error("Duplicate initialization observation: $key")
        index[key]=r
    end
    for block in ("all","main","cauchy"), setting in PAPER_G_SETTINGS
        inputs=sort!(unique(_paper_input(r) for r in inventory if r["problem"]=="P2" &&
            r["block"] in ("main","cauchy") && (block=="all" || r["block"]==block)))
        for init in ("G0","G1","G2")
            selected=[index[(input,setting,init)] for input in inputs if haskey(index,(input,setting,init))]
            success=filter(_report_success,selected)
            ratios=Dict{String,Any}()
            if init!="G0"
                for metric in ("iterations","g_evals","primary_seconds")
                    values=Float64[];absent=failed=missing_cost=zero=joint=0
                    for input in inputs
                        original=get(index,(input,setting,"G0"),nothing)
                        other=get(index,(input,setting,init),nothing)
                        if isnothing(original) || isnothing(other)
                            absent+=1
                        elseif !_report_success(original) || !_report_success(other)
                            failed+=1
                        else
                            joint+=1
                            den=_report_metric(original,metric);num=_report_metric(other,metric)
                            if !_report_valid(den) || !_report_valid(num)
                                missing_cost+=1
                            elseif iszero(den)
                                zero+=1
                            else
                                push!(values,num/den)
                            end
                        end
                    end
                    geo=isempty(values) ? nothing : any(iszero,values) ? 0. : exp(mean(log,values))
                    ratios[metric]=Dict("geomean"=>geo,"median"=>_report_median(values),
                        "eligible"=>length(inputs),"joint_success"=>joint,"n_used"=>length(values),
                        "excluded"=>length(inputs)-length(values),"missing_run"=>absent,
                        "failed"=>failed,"missing_cost"=>missing_cost,"zero_denominator"=>zero)
                end
            end
            push!(result,Dict("block"=>block,"setting"=>setting,"initialization"=>init,
                "eligible"=>length(inputs),"observed"=>length(selected),"success"=>length(success),
                "work"=>Dict(m=>_paper_summary(_report_metric(r,m) for r in success)
                    for m in ("iterations","g_evals","primary_seconds")),"ratios"=>ratios))
        end
    end
    result
end

function paper_initialization_complete(rows,init)
    selected=filter(r->r["block"]=="all" && r["initialization"]==init,rows)
    length(selected)==length(PAPER_G_SETTINGS) &&
        all(r->r["eligible"]>0 && r["observed"]==r["eligible"],selected)
end
