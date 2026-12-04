"""Certified input-dependent constants, computed outside a method's measured work."""
function experiment_rate_constants(problem,point,config)
    p=config isa ComparatorConfig ? config.core : config
    beta_upper=p.beta_rule==:fixed ? p.beta : p.beta_max
    beta_lower=p.beta_rule==:fixed ? p.beta : p.beta_min
    interval_scope(256) do C,T
        energy=_upper(sum(interval_values(problem,point,256;include_g=true)))
        infimum=problem.power===nothing ? BigFloat(0) :
            _lower(sum(C(problem.linear_s)*C(problem.centers[1,i])-
                C(problem.linear_s)^2/(C(2)*C(problem.rho[i])) for i in 1:problem.m))
        eta=min(p.eta,1-p.theta)
        constants=Dict{String,Any}("energy_upper"=>energy,"energy_infimum_lower"=>infimum,
            "eta_minimum"=>eta,"m"=>problem.m,"sigma"=>p.sigma,
            "beta_upper"=>beta_upper,"beta_lower"=>beta_lower,
            "gap_abs"=>p.gap_abs,"gap_rel"=>p.gap_rel,
            "quadratic_upper_applicable"=>problem.power===nothing,
            "rate_theory_applicable"=>problem.power===nothing && p.control in (:N0,:N1,:N3),
            "envelope_kind"=>"exact-trajectory reference; numerical gaps audited separately")
        if constants["rate_theory_applicable"]
            bound=liu_parameter(problem,point)
            lipschitz=bound.L
            if bound.kind==:regional
                source=bound.inputs
                segment=_upper(C(source["base_radius"])+C(beta_upper)*C(source["gradient_bound"])+C(1))
                components=BigFloat[]
                for i in 1:problem.m
                    smooth=sum(C(problem.kappa[j,i])*let radius=C(segment)+C(source["anchor_radii"][i][j])
                        radius/tanh(radius)
                    end for j in axes(problem.kappa,1))
                    push!(components,max(BigFloat(problem.rho[i]),_upper(smooth)))
                end
                lipschitz=maximum(components)
                constants["segment_radius"]=segment
            end
            ratio=_lower((C(2)-C(p.sigma))/(C(beta_upper)*C(lipschitz)))
            alpha=min(BigFloat(1),_lower(C(p.gamma)*C(min(BigFloat(1),ratio))))
            alpha>0 || throw(ArgumentError("rate envelope has no positive step bound"))
            constant=_upper((C(energy)-C(infimum))/(C(eta)*C(problem.m)*C(p.sigma)*C(alpha)))
            constants["lipschitz_upper"]=lipschitz
            constants["alpha_star"]=alpha
            constants["criticality_constant"]=constant
            constants["displacement_constant"]=_upper(sqrt(C(2)*C(beta_upper)*C(constant)))
        end
        constants
    end
end

"""Running certified bands and the finite-gap audit at recorded numerical points."""
function experiment_rate_evidence_rows(row,histories;models=[],constants=Dict())
    snapshots=Dict{Any,Any}(); references=Dict{Any,Any}()
    for model in models
        _experiment_child_matches(model,row;kind="model_problem") || continue
        string(_experiment_field(model,"status"))=="certified" || continue
        phase=string(_experiment_field(model,"phase"))
        phase=="native" && (snapshots[_experiment_field(model,"k")]=model)
        _runtime_exact_rational(_experiment_field(model,"beta"))==1 &&
            (references[_experiment_field(model,"k")]=model)
    end
    min_lower=nothing; min_upper=nothing; norm_lower=nothing; norm_upper=nothing
    alpha_min=nothing; eta_min=nothing; gap_sum=big(0)//big(1); count=0; controls_valid=true
    constants=merge(Dict{String,Any}(string(k)=>v for (k,v) in pairs(constants)),
        _experiment_value(row,"rate_constants",Dict{String,Any}()))
    output=Dict{String,Any}[]
    for history in histories
        _experiment_child_matches(history,row) || continue
        (_experiment_field(history,"accepted")==true || string(_experiment_field(history,"status"))=="accepted") || continue
        k=_experiment_field(history,"k"); model=get(snapshots,k,nothing)
        model===nothing && continue
        local_models=haskey(references,k) && references[k]!==model ? [model,references[k]] : [model]
        raw=only(collect(experiment_rate_rows(row,[history];models=local_models,constants)))
        lower=-_runtime_exact_rational(_experiment_field(model,"upper"))
        upper=-_runtime_exact_rational(_experiment_field(model,"lower"))
        gap=_runtime_exact_rational(_experiment_field(model,"gap"))
        beta=_runtime_exact_rational(_experiment_field(model,"beta"))
        alpha=_runtime_exact_rational(_experiment_field(history,"alpha"))
        gap>=0 && beta>0 && alpha>0 || throw(ArgumentError("invalid rate certificate data"))
        min_lower=min_lower===nothing ? lower : min(min_lower,lower)
        min_upper=min_upper===nothing ? upper : min(min_upper,upper)
        alpha_min=alpha_min===nothing ? alpha : min(alpha_min,alpha)
        gap_sum+=gap; count+=1
        controls_valid &= _experiment_field(history,"control_valid")==true
        eta=_comparator_bound_pair(_experiment_field(history,"eta"))
        if eta===nothing || eta[1]<=0
            controls_valid=false
        else
            eta_min=eta_min===nothing ? eta[1] : min(eta_min,eta[1])
        end
        raw["nonterminal_updates"]=count
        raw["min_native_criticality_lower"]=min_lower
        raw["min_native_criticality_upper"]=min_upper
        raw["gap_sum"]=gap_sum; raw["minimum_alpha"]=alpha_min; raw["minimum_eta"]=eta_min
        bounds=_experiment_field(history,"vnorm_bounds")
        if bounds!==nothing
            pair=_comparator_bound_pair(bounds)
            if pair!==nothing
                exact=interval_scope(256) do C,T
                    error=sqrt(C(2)*C(beta)*C(gap))
                    (max(BigFloat(0),_lower(C(pair[1])-error)),_upper(C(pair[2])+error))
                end
                raw["numerical_norm_lower"],raw["numerical_norm_upper"]=pair
                raw["exact_norm_lower"],raw["exact_norm_upper"]=exact
                norm_lower=norm_lower===nothing ? exact[1] : min(norm_lower,exact[1])
                norm_upper=norm_upper===nothing ? exact[2] : min(norm_upper,exact[2])
                raw["min_exact_norm_lower"]=norm_lower; raw["min_exact_norm_upper"]=norm_upper
            end
        end
        if get(constants,"rate_theory_applicable",false)
            raw["criticality_envelope"]=interval_scope((C,T)->
                _upper(C(constants["criticality_constant"])/C(count)),256)
            raw["displacement_envelope"]=interval_scope((C,T)->
                _upper(C(constants["displacement_constant"])/sqrt(C(count))),256)
        end
        required=("energy_upper","energy_infimum_lower","eta_minimum","m","sigma","beta_upper")
        if controls_valid && all(haskey(constants,key) for key in required)
            audit=interval_scope(256) do C,T
                value=(C(constants["energy_upper"])-C(constants["energy_infimum_lower"]))/
                    (C(eta_min)*C(constants["m"])*C(constants["sigma"])*C(alpha_min)*C(count))+
                    C(gap_sum)/C(count)
                _upper(value),_upper(sqrt(C(2)*C(constants["beta_upper"])*value))
            end
            raw["finite_gap_criticality_bound"],raw["finite_gap_norm_bound"]=audit
            raw["finite_audit_violation"]=min_lower>_runtime_exact_rational(audit[1])
        else
            raw["finite_audit_reason"]="verified controls or energy constants unavailable"
        end
        push!(output,raw)
    end
    output
end
