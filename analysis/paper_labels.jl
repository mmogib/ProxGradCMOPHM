const PAPER_LABELS = let labels=Dict{String,String}()
    for rule in ("fixed","spectral"),n in 0:3
        labels["explicit_n$(n)_$(rule)"]="Algorithm 1, (N$n), "*(rule=="fixed" ? "β=1" : "spectral")
    end
    for rule in ("fixed","spectral")
        suffix=rule=="fixed" ? "β=1" : "spectral"
        labels["objective_n3_$rule"]="Full-objective acceptance, (N3), $suffix"
        labels["parameter_$rule"]="Re-solve, $suffix"
    end
    merge!(labels,Dict("lipschitz"=>"Liu et al.","regularization"=>"Trust region",
        "cg_armijo"=>"GCG, Armijo","cg_nonmonotone"=>"GCG, nonmonotone",
        "bento_subgradient"=>"Subgradient","tanabe_armijo"=>"Tanabe et al.",
        "bello_explicit"=>"Bello-Cruz et al.","chen_average"=>"Chen et al.",
        "peng_max"=>"Peng et al., max-type","peng_average"=>"Peng et al., average-type",
        "zhao_gumo"=>"Zhao et al.","scalarization"=>"Scalarization"))
end

paper_tex_label(setting)=replace(PAPER_LABELS[setting],"β=1"=>raw"$\beta=1$")

function paper_group_label(group;tex=false)
    label=get(Dict("P1"=>"Problem 1","P2"=>"Problem 2",
        "P2-C1"=>"Problem 2 (C¹ variant)","P3"=>"Problem 3",
        "P3 common"=>"Problem 3: all cases","P3 compact B"=>"Problem 3: ball constraint",
        "P3 finite DC"=>"Problem 3: no indicator","P4"=>"Problem 4 (local)",
        "P4 (local threshold)"=>"Problem 4 (local)"),group,nothing)
    isnothing(label) && throw(ArgumentError("unknown report population: $group"))
    tex ? replace(label,"C¹"=>raw"$C^1$") : label
end

function paper_variant_label(problem,block)
    problem=="P1" && return uppercase(block)
    if problem=="P2"
        label=get(Dict("main"=>"Squared distance, weighted l1",
            "extension"=>"Higher dimensions, weighted l1","cauchy"=>"Cauchy loss",
            "c1"=>"C¹ non-Lipschitz smooth term","robust"=>"Support functions"),block,nothing)
        isnothing(label) || return label
    elseif problem=="P3"
        block=="two_minimizer" && return "Two model minimizers"
        matchvalue=match(r"^([dchb]+)_(squared|cauchy)$",block)
        if !isnothing(matchvalue)
            names=Dict('d'=>"distance",'c'=>"cosh",'h'=>"half-plane",'b'=>"ball")
            return join((names[c] for c in matchvalue[1])," / ")*", "*
                (matchvalue[2]=="squared" ? "squared-distance loss" : "Cauchy loss")
        end
    elseif problem=="P4"
        matchvalue=match(r"^(frobenius|likelihood)_n(\d+)_m(\d+)$",block)
        if !isnothing(matchvalue)
            return uppercasefirst(matchvalue[1])*", n="*matchvalue[2]*", m="*matchvalue[3]
        end
    end
    throw(ArgumentError("unknown report variant: $problem / $block"))
end

const PAPER_METRIC_LABELS = Dict("iterations"=>"Iterations","model_solves"=>"Model solves",
    "f_evals_scalar"=>"Total f evaluations","g_evals"=>"g evaluations",
    "f_evals_accepted"=>"Accepted-trial f evaluations","f_evals_rejected"=>"Rejected-trial f evaluations",
    "g_evals_accepted_trials"=>"Accepted-trial g evaluations","g_evals_rejected_trials"=>"Rejected-trial g evaluations",
    "primary_seconds"=>"time (s)","inclusive_seconds"=>"Inclusive time (s)",
    "process_cpu_seconds"=>"Process CPU time (s)","time_model"=>"Inner solve time (s)",
    "time_assess"=>"Assessment time (s)","grad_evals"=>"Gradient evaluations",
    "assessment_solves"=>"Separate assessment models","model_calls"=>"Total model and backend calls",
    "model_inner_iters"=>"Total inner iterations","radial_solves"=>"Radial searches",
    "radial_iterations"=>"Radial iterations","angular_cells"=>"Angular/radial cells",
    "model_component_evals"=>"Inner model component evaluations",
    "incumbent_evaluations"=>"Candidate endpoint checks",
    "feasibility_refinements"=>"Inward feasibility refinements",
    "local_measure"=>"Local beta-one measure","spd_candidate_checks"=>"Independent candidate checks",
    "spd_feasibility_rejections"=>"Infeasible solver results","spd_warm_attempts"=>"Transported starts",
    "spd_warm_wins"=>"Transported-start wins","spd_warm_ties"=>"Transported-start ties",
    "spd_warm_halvings"=>"Warm-start restoration halvings","spd_native_calls"=>"Local solver calls",
    "spd_model_component_evals"=>"Local model component evaluations","spd_constraint_evals"=>"Local constraint evaluations",
    "spd_rounding_moves"=>"Returned endpoint corrections",
    "spd_largest_box_violation"=>"Largest returned eigenvalue violation",
    "spd_largest_rounding_move"=>"Largest endpoint correction (Frobenius norm)")

