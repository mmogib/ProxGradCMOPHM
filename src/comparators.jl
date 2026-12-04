const COMPARATOR_VERSION="1.0.5"
const COMPARATOR_DEFAULTS=merge(P2_DEFAULTS,(method=:R_fixed,
    beta_guard=2.0^-40,sigma_guard=2.0^40,tr_accept=.1,tr_expand=.75,
    tr_decrease=.5,tr_increase=2.0,tr_source_upper=4.0,
    tr_minimum=1e-6,tr_initial=1.0))

"""The prescribed comparator and its validated common solver settings."""
struct ComparatorConfig
    core::P2Config
    values::NamedTuple
    function ComparatorConfig(;method=:R_fixed,kwargs...)
        method in (:R_fixed,:R_spectral,:P_fixed,:P_spectral,:Liu,:TR) ||
            throw(ArgumentError("invalid comparator method"))
        control=method in (:R_fixed,:R_spectral) ? :N3 : :N0
        beta_rule=method in (:R_spectral,:P_spectral) ? :spectral : :fixed
        supplied=(;kwargs...)
        get(supplied,:control,control)==control || throw(ArgumentError("incompatible comparator control"))
        get(supplied,:beta_rule,beta_rule)==beta_rule || throw(ArgumentError("incompatible beta policy"))
        get(supplied,:initialization,:G0)==:G0 || throw(ArgumentError("comparators require G0"))
        get(supplied,:beta,1.0)==1.0 || throw(ArgumentError("comparators start with beta=1"))
        core=P2Config(;merge((control=control,beta_rule=beta_rule),supplied)...)
        values=merge(COMPARATOR_DEFAULTS,core.values,(method=method,))
        new(core,values)
    end
end
Base.getproperty(p::ComparatorConfig,s::Symbol)=s in (:core,:values) ? getfield(p,s) :
    getproperty(getfield(p,:values),s)

"""One smooth-gradient enclosure per precision at one unchanged base point."""
function _comparator_model_cache(prob,x,ledger)
    cache=Dict{Int,Any}()
    function data(beta,bits)
        _check_budget(ledger)
        base=if haskey(cache,bits)
            _count!(ledger,:smooth_gradient_reuses)
            cache[bits]
        else
            cache[bits]=interval_model_data(prob,x,1.0,bits;ledger)
        end
        interval_scope(bits) do C,T
            base isa L1Model ? L1Model(base.G,base.h,base.penalty,base.z,C(beta);
                exact_z=base.exact_z,exact_penalty=base.exact_penalty) :
                RobustModel(base.G,base.h,base.z,C(beta),base.polytopes;exact_z=base.exact_z)
        end
    end
end

function _cached_comparator_solve(prob,cache;beta,ledger,kwargs...)
    oracle=bits->cache(beta,bits)
    prob.polytopes===nothing ? solve_model(nothing;oracle,ledger,kwargs...) :
        _solve_robust_model(;oracle,ledger,kwargs...)
end

"""P clips each new initial proposal, including the nonfinite S fallback."""
function _comparator_initial_beta(config,proposal,info)
    chosen=clamp(proposal,config.beta_min,config.beta_max)
    clipped=chosen!=proposal
    info[:beta_initial_clipped]=clipped
    clipped && (info[:beta_clipped]=true)
    chosen,info
end

"""TR uses the candidate model value, with a positive certified denominator."""
function _tr_ratio(base,endpoint,value)
    _upper(value)<0 || return nothing
    _interval_min(base.-endpoint)/(-value)
end
function _tr_ratio_decision(ratio)
    ratio===nothing && return :unresolved
    # Convert the thresholds in the same outward arithmetic as the ratio.
    T=typeof(IA.inf(ratio)); low=IA.interval(T,.1); high=IA.interval(T,.75)
    _lower(ratio)>=_upper(high) && return :expanded
    _lower(ratio)>=_upper(low) && _upper(ratio)<_lower(high) && return :accepted
    _upper(ratio)<_lower(low) && return :rejected
    :unresolved
end

"""Run one prescribed P2 comparison method with the common certificate policy."""
function solve_comparator(prob::P2Problem,x0::ProductPoint;config=nothing,
        track::Bool=false,callback=nothing,penalty_hook=nothing,clock=time_ns)
    c=config===nothing ? (prob.polytopes===nothing ? ComparatorConfig() :
        ComparatorConfig(time_limit=600.0,inner_time_limit=120.0)) : config
    c isa ComparatorConfig || throw(ArgumentError("expected ComparatorConfig"))
    _solve_p2(prob,x0;config=c.core,track,callback,penalty_hook,clock,comparator=c.method)
end
