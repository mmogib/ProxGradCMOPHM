const SPD_METHOD_VERSION = "1.0.0"
const SPD_METHOD_DEFAULTS = merge(EUCLIDEAN_METHOD_DEFAULTS,(max_precision=53,))

"""The common settings and both compact-domain conditional-gradient adaptations."""
spd_settings() = filter(s->s.method in (:core,:full_objective,:parameter,:lipschitz,
    :regularization,:cg_armijo,:cg_nonmonotone),euclidean_settings())
spd_settings(::SPDProblem) = spd_settings()

_outer_local_model(::SPDProblem) = true
_outer_initial_point(::SPDProblem,x) = spd_point(x)
_outer_components(p::SPDProblem) = p.m
_outer_step(::SPDProblem,x,d,t) = spd_step(x,d,t)
_outer_call_model(model,p::SPDProblem,x,b,assessment;kwargs...) =
    model(p,x,b;assessment,kwargs...)

function _outer_check_model(::SPDProblem,model)
    model.status == :local_candidate && model.threshold_eligible && isfinite(model.value) ||
        throw(ModelBudgetError(:fail_inner_local,"no eligible local optimizer result"))
end

function _outer_stopping_metrics(::SPDProblem,evidence,reason)
    global_reason = "SPD uses a local model solve without global criticality bounds"
    available = !isnothing(evidence)
    Dict{Symbol,Any}(:final_crit_lower=>nothing,:final_crit_upper=>nothing,
        :final_crit_beta=>nothing,:final_crit_source=>:unavailable,
        :current_interval_reason=>global_reason,:final_crit_reason=>global_reason,
        :final_local_measure=>available ? evidence.measure : nothing,
        :final_local_value=>available ? evidence.value : nothing,
        :final_local_beta=>available ? evidence.beta : nothing,
        :final_local_source=>available ? evidence.source : :unavailable,
        :final_local_reason=>available ? nothing : "no local assessment at the final point: $reason")
end

function _outer_accepted_point(p::SPDProblem,trial,bits,max_precision)
    x = spd_endpoint(trial)
    spd_feasible(p,x) || throw(ModelBudgetError(:fail_inner_local,
        "accepted point failed the independent spectral box check"))
    x
end

function _euclidean_eval(p::SPDProblem,x,counts,bits;smooth=false,support=false,component=nothing)
    n = isnothing(component) ? p.m : 1
    smooth && _euclidean_count!(counts,:f_evals,n)
    support && _euclidean_count!(counts,:outer_support_evals,n)
    values = spd_bounds(p,x;bits,component,smooth,support)
    (;f=_euclidean_intervals(values.smooth),g=_euclidean_intervals(values.support))
end

function _outer_liu_scale(p::SPDProblem,x,ledger,bits,max_precision)
    euclidean_checkpoint!(ledger)
    info = spd_liu_info(p,x;bits)
    _euclidean_count!(ledger.counts,:liu_matrix_norm_evals,info.matrix_norm_evals)
    euclidean_checkpoint!(ledger)
    info.l
end

function _outer_spectral_pair(p::SPDProblem,old_x,x,model,counts)
    _euclidean_count!(counts,:outer_grad_evals,p.m)
    _euclidean_count!(counts,:grad_evals_accepted,p.m)
    gradients = spd_gradients(p,x)
    _euclidean_count!(counts,:parallel_transport_calls)
    _euclidean_count!(counts,:log_calls)
    spd_spectral_pair(p,old_x,x,model.gradients,gradients,model.omega)
end

"""Run an SPD method with an explicitly local, beta-one stopping assessment."""
function solve_spd(p::SPDProblem,x0;setting="explicit_n0_fixed",track=false,callback=nothing,
        retain_path=false,model=spd_model,clock=_euclidean_clock,kwargs...)
    cfg = _outer_options(SPD_METHOD_DEFAULTS,(;kwargs...),"SPD")
    id = setting isa NamedTuple ? setting.id : String(setting)
    settings = spd_settings(p)
    idx = findfirst(s->s.id==id,settings)
    isnothing(idx) && throw(ArgumentError("ineligible SPD setting $id"))
    s = settings[idx]
    x = spd_point(x0)
    length(x)==p.n*(p.n+1)÷2 && all(isfinite,x) && spd_feasible(p,x) ||
        throw(ArgumentError("the initial SPD point must lie in the spectral box"))

    previous = Ref{Union{Nothing,NamedTuple}}(nothing)
    function with_warm_start(p,x,b;ledger,kwargs...)
        accepted = previous[]
        warm_start = if !isnothing(accepted)
            # The oracle invokes transport inside its cumulative solve clock.
            () -> begin
                _euclidean_count!(ledger.counts,:parallel_transport_calls)
                spd_transport(accepted.base,x,accepted.direction)
            end
        else
            nothing
        end
        model(p,x,b;ledger,warm_start,kwargs...)
    end
    function remember_accepted(base,model)
        previous[] = (;base=copy(base),direction=copy(model.direction))
    end
    result = setprecision(BigFloat,128) do
        _euclidean_run(p,x,s,cfg,with_warm_start,nothing,nothing,clock,track,callback,53;
            retain_path,accepted_model_fn=remember_accepted)
    end
    if s.method in (:cg_armijo,:cg_nonmonotone)
        result.metrics[:theory_scope] = "heuristic compact-domain conditional-gradient adaptation"
    end
    result
end
