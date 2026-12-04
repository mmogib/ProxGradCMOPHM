# Portable specifications and deterministic work for the P2 benchmark.

const EXPERIMENT_GRID_VERSION = 1

"""The fourteen numerical settings, using descriptive stable identifiers."""
function experiment_settings()
    settings = Dict{String,Any}[]
    for rule in ("fixed", "spectral"), control in 0:3
        push!(settings, Dict("id" => "explicit_n$(control)_$rule", "method" => "core",
            "control" => "N$control", "beta_rule" => rule))
    end
    for rule in ("fixed", "spectral")
        push!(settings, Dict("id" => "objective_n3_$rule", "method" => "full_objective",
            "control" => "N3", "beta_rule" => rule))
        push!(settings, Dict("id" => "parameter_$rule", "method" => "parameter",
            "control" => "N0", "beta_rule" => rule))
    end
    push!(settings, Dict("id" => "lipschitz", "method" => "lipschitz",
        "control" => "N0", "beta_rule" => "fixed"))
    push!(settings, Dict("id" => "regularization", "method" => "regularization",
        "control" => "N0", "beta_rule" => "fixed"))
    return settings
end

"""The twenty-one prespecified comparisons, with left/right orientation retained."""
function experiment_pairs()
    pairs = NamedTuple{(:id, :group, :left, :right),Tuple{String,String,String,String}}[]
    function add(group, left, right)
        push!(pairs, (; id="$(left)_against_$(right)", group, left, right))
    end
    for control in (1, 3), right in ("lipschitz", "regularization")
        add("headline", "explicit_n$(control)_spectral", right)
    end
    for rule in ("fixed", "spectral")
        add("smooth_trials", "explicit_n3_$rule", "objective_n3_$rule")
    end
    for (left, right) in (("explicit_n0_fixed", "parameter_fixed"),
            ("explicit_n0_spectral", "parameter_spectral"),
            ("explicit_n1_spectral", "parameter_spectral"),
            ("explicit_n3_spectral", "parameter_spectral"),
            ("explicit_n3_fixed", "parameter_fixed"))
        add("model_resolves", left, right)
    end
    for rule in ("fixed", "spectral"), control in 1:3
        add("controls", "explicit_n$(control)_$rule", "explicit_n0_$rule")
    end
    for control in 0:3
        add("beta_policy", "explicit_n$(control)_spectral", "explicit_n$(control)_fixed")
    end
    return pairs
end

_experiment_hash(value) = bytes2hex(sha256(_canonical_json(value)))

function _experiment_json(value)
    value isa AbstractDict && return Dict{String,Any}(string(k) => _experiment_json(v) for (k, v) in value)
    value isa NamedTuple && return Dict{String,Any}(string(k) => _experiment_json(v) for (k, v) in pairs(value))
    value isa Symbol && return string(value)
    value isa AbstractVector && return [_experiment_json(v) for v in value]
    return value
end

function _experiment_spec(record)
    raw = _experiment_json(record)
    raw isa AbstractDict || throw(ArgumentError("an input specification must be a dictionary or named tuple"))
    return haskey(raw, "instance") ? Dict{String,Any}(raw["instance"]) : raw
end

function _experiment_numerical_spec(record)
    spec = _experiment_spec(record)
    all(haskey(spec, k) for k in ("block", "d", "q", "m", "base_id")) ||
        throw(ArgumentError("incomplete benchmark input specification"))
    block = spec["block"]
    block in ("main", "extension", "c1", "robust", "cauchy") ||
        throw(ArgumentError("unsupported benchmark input block: $block"))
    for k in ("d", "q", "m", "base_id")
        spec[k] isa Integer && spec[k] >= (k == "base_id" ? 0 : 1) ||
            throw(ArgumentError("invalid benchmark input field: $k"))
    end
    keys = ["block", "d", "q", "m", "base_id"]
    append!(keys, block == "c1" ? ["p", "variant"] :
        block == "cauchy" ? ["c"] : block == "robust" ? ["h"] : String[])
    all(haskey(spec, k) for k in keys) || throw(ArgumentError("missing block-specific input field"))
    return Dict{String,Any}(k => spec[k] for k in keys)
end

"""Logical instance identity, independent of paths, ordering and session metadata."""
_experiment_instance_key(spec) = _experiment_hash(_experiment_numerical_spec(spec))

function _experiment_clusters(spec)
    block = spec["block"]
    draw = Dict{String,Any}(k => spec[k] for k in ("block", "d", "q", "m", "base_id"))
    block == "robust" && (draw["h"] = spec["h"])
    cluster = _experiment_hash(draw)
    pooled = copy(draw)
    if block == "c1"
        pooled["block"] = "main"
        pooled["base_id"] = spec["base_id"] == 0 ? 0 : 2 * spec["base_id"] - 1
    end
    return cluster, _experiment_hash(pooled)
end

function _experiment_enrich_spec(record)
    spec = _experiment_numerical_spec(record)
    raw = _experiment_spec(record)
    count = get(raw, "starts", spec["block"] == "main" ? 10 : 5)
    count isa Integer && count > 0 || throw(ArgumentError("input start count must be a positive integer"))
    spec["starts"] = Int(count)
    spec["cluster_id"], spec["pooled_cluster_id"] = _experiment_clusters(spec)
    return spec
end

"""Problem 2 inputs, or the dedicated base-zero compilation warm-up grid."""
function experiment_grid(; warmup=false)
    # Measured and base-zero warm-up inputs share the same structural grid.
    robust = filter(c -> c.q in (20,100), robust_configurations())
    structural = vcat(p2_structures(), robust)
    records = Dict{String,Any}[]
    for config in structural
        bases = warmup ? (0:0) : (config.block == :main ? (1:6) : (1:3))
        for base_id in bases
            push!(records, _experiment_enrich_spec(merge(_experiment_json(config), Dict("base_id" => base_id))))
        end
    end
    return records
end

_experiment_priority(start_id) = start_id == 1 ? 1 : start_id <= 3 ? 2 : start_id <= 5 ? 3 : 4
_experiment_eligible(spec, setting) = !(spec["block"] == "c1" && setting == "lipschitz")

function _experiment_task(spec, setting, phase; start_id=1, initialization="G0", beta=1.0,
                          gap_abs=1e-7, gap_rel=0.01, rate_mode=false, replicate=1,
                          copies=1, group_key="")
    instance = _experiment_enrich_spec(spec)
    # Only numerical choices enter the logical task identity. Copies and grouping
    # are persisted scheduling decisions; ordinal and session never enter it.
    choices = Dict{String,Any}("version" => EXPERIMENT_GRID_VERSION, "phase" => string(phase),
        "instance_key" => _experiment_instance_key(instance), "setting" => string(setting),
        "start_id" => Int(start_id), "initialization" => string(initialization),
        "beta" => Float64(beta), "gap_abs" => Float64(gap_abs), "gap_rel" => Float64(gap_rel),
        "rate_mode" => Bool(rate_mode), "replicate" => Int(replicate))
    task = Dict{String,Any}(k => v for (k, v) in choices if k != "version")
    merge!(task, Dict("key" => _experiment_hash(choices), "instance" => instance,
        "priority" => _experiment_priority(start_id), "copies" => Int(copies),
        "group_key" => string(group_key), "ordinal" => 0))
    return task
end

function _experiment_seed(role)
    return protocol_seed(; family=:benchmark, d=0, q=0, m=0, base_id=0, role)
end

function _experiment_order!(tasks, phase)
    # Sorting before the seeded shuffle makes input enumeration order immaterial.
    sort!(tasks; by=t -> t["key"])
    rng = StableRNGs.StableRNG(_experiment_seed(string(phase)))
    if phase == :counting
        ordered = Dict{String,Any}[]
        for priority in 1:4
            append!(ordered, shuffle(rng, filter(t -> t["priority"] == priority, tasks)))
        end
        tasks = ordered
    else
        shuffle!(rng, tasks)
    end
    for (ordinal, task) in enumerate(tasks)
        task["ordinal"] = ordinal
    end
    return tasks
end

function _experiment_counting_times(counting)
    times = Dict{String,Float64}()
    for record in counting
        row = _experiment_json(record)
        haskey(row, "key") || continue
        value = get(row, "outer_seconds", get(row, "time_inclusive", nothing))
        value isa Real && isfinite(value) && value > 0 ||
            throw(ArgumentError("counting times must be finite and strictly positive"))
        key = string(row["key"])
        haskey(times, key) && times[key] != Float64(value) &&
            throw(ArgumentError("conflicting selected counting times"))
        times[key] = Float64(value)
    end
    return times
end

function _experiment_timing_work(records, counting)
    times = _experiment_counting_times(counting)
    isempty(times) && throw(ArgumentError("timing requires selected counting observations"))
    specs = sort!([_experiment_enrich_spec(r) for r in records]; by=_experiment_instance_key)
    rng = StableRNGs.StableRNG(_experiment_seed("timing_groups"))
    shuffle!(rng, specs)
    settings = [s["id"] for s in experiment_settings()]
    tasks = Dict{String,Any}[]
    for spec in specs
        instance_key = _experiment_instance_key(spec)
        group = _experiment_hash(Dict("phase" => "timing", "instance_key" => instance_key, "start_id" => 1))
        order = shuffle(rng, filter(s -> _experiment_eligible(spec, s), settings))
        copies = Dict{String,Int}()
        for setting in order
            previous = _experiment_task(spec, setting, :counting)
            haskey(times, previous["key"]) ||
                throw(ArgumentError("missing first-start counting time for $instance_key / $setting"))
            seconds = times[previous["key"]]
            inverse = inv(seconds)
            inverse <= typemax(Int) || throw(ArgumentError("counting time requires too many timing copies"))
            copies[setting] = seconds < 1 ? ceil(Int, inverse) : 1
        end
        # A seeded base permutation and successive cyclic shifts retain one
        # occurrence of every eligible setting per round and balance positions.
        for replicate in 1:3, position in eachindex(order)
            setting = order[mod1(position + replicate - 1, length(order))]
            push!(tasks, _experiment_task(spec, setting, :timing; replicate,
                copies=copies[setting], group_key=group))
        end
    end
    for (ordinal, task) in enumerate(tasks)
        task["ordinal"] = ordinal
    end
    return tasks
end

"""
    experiment_work(phase; records=experiment_grid(), counting=[])

Build an immutable logical work list. Timing has three complete balanced rounds
per first start and fixes its copy count from positive selected counting times.
The other phases are counts, initializations, accuracy, fixed stepsizes and rates.
"""
function experiment_work(phase::Symbol; records=experiment_grid(), counting=[])
    phase in (:counting, :timing, :initialization, :accuracy, :stepsize, :rate) ||
        throw(ArgumentError("unsupported benchmark phase: $phase"))
    specs = [_experiment_enrich_spec(r) for r in records]
    length(unique(_experiment_instance_key(s) for s in specs)) == length(specs) ||
        throw(ArgumentError("duplicate benchmark input specification"))
    phase == :timing && return _experiment_timing_work(specs, counting)
    settings = [s["id"] for s in experiment_settings()]
    tasks = Dict{String,Any}[]
    for spec in specs
        if phase == :counting
            for start_id in 1:spec["starts"], setting in settings
                _experiment_eligible(spec, setting) || continue
                push!(tasks, _experiment_task(spec, setting, phase; start_id))
            end
        elseif phase == :initialization
            spec["block"] in ("main", "cauchy") || continue
            for start_id in 1:spec["starts"], control in (0, 3), rule in ("fixed", "spectral"), initialization in ("G1", "G2")
                push!(tasks, _experiment_task(spec, "explicit_n$(control)_$rule", phase;
                    start_id, initialization))
            end
        elseif phase == :accuracy
            spec["base_id"] == 1 || continue
            for setting in settings
                _experiment_eligible(spec, setting) || continue
                push!(tasks, _experiment_task(spec, setting, phase; gap_abs=1e-10, gap_rel=1e-4))
            end
        elseif phase == :stepsize
            spec["base_id"] == 1 || continue
            for control in 0:3, beta in (0.25, 4.0)
                push!(tasks, _experiment_task(spec, "explicit_n$(control)_fixed", phase; beta))
            end
        elseif phase == :rate
            spec["d"] == 2 && spec["q"] == 100 && spec["m"] in (2, 3) || continue
            eligible = spec["block"] == "main" || (spec["block"] == "c1" &&
                spec["variant"] == "return" && spec["p"] == 1.5)
            eligible || continue
            for control in (0, 1, 3), rule in ("fixed", "spectral")
                push!(tasks, _experiment_task(spec, "explicit_n$(control)_$rule", phase;
                    gap_abs=1e-10, rate_mode=true))
            end
        end
    end
    return _experiment_order!(tasks, phase)
end
