# Shared structural and backend compilation warm-up; excluded from measured work.

"""Load dedicated base-zero warm-up inputs without changing measured inputs."""
function _experiment_warmup_input(record;root=_experiment_root())
    spec=_experiment_enrich_spec(record)
    spec["base_id"]==0 || throw(ArgumentError("warm-up requires dedicated base-zero inputs"))
    if spec["block"]=="robust"
        raw=_experiment_numerical_spec(spec)
        config=(; (Symbol(k)=>(k in ("block","variant") ? Symbol(v) : v) for (k,v) in raw)...)
        input=load_robust_input(config;root)
        return input.problem,input.starts
    end
    _experiment_generate(spec;instance_fn=generate_instance,starts_fn=generate_starts)
end

function _experiment_warmup_specs(records)
    selected = Dict{Tuple,Dict{String,Any}}()
    for record in records
        spec = _experiment_enrich_spec(record)
        spec["base_id"] == 0 || throw(ArgumentError("warm-up requires dedicated base-zero inputs"))
        key = (spec["block"], spec["d"], spec["q"], spec["m"])
        haskey(selected, key) || (selected[key] = spec)
    end
    return [selected[k] for k in sort!(collect(keys(selected)))]
end

function _experiment_record_value(row, key, default=nothing)
    if row isa AbstractDict
        haskey(row, string(key)) && return row[string(key)]
        haskey(row, Symbol(key)) && return row[Symbol(key)]
    elseif hasproperty(row, Symbol(key))
        return getproperty(row, Symbol(key))
    end
    return default
end

function _experiment_record_metric(row, key, default=nothing)
    value = _experiment_record_value(row, key)
    value === nothing || ismissing(value) || return value
    return _experiment_record_value(_experiment_record_value(row, "metrics", Dict()), key, default)
end

function _experiment_backend_warmup(;actions=nothing)
    began = time_ns()
    data = L1Model([1.0 0.0 -1.0; 0.0 1.0 -1.0],
        [0.2 -0.1 0.1; -0.1 0.2 0.1], fill(0.1, 2, 3), [0.2, -0.1], 1.0)
    diagnostics = Dict{Symbol,Any}()
    native = () -> begin
        _highs_candidate(data, 5.0; diagnostics)
        _experiment_json(diagnostics)
    end
    result = Dict{String,Any}("records" => Dict{String,Any}[])
    backend_actions=actions===nothing ? (("native_float64",native),
        ("bigfloat_candidate",_runtime_backend_warmup),("support_lps",_robust_backend_warmup)) : actions
    for (name, action) in backend_actions
        started = time_ns()
        record = Dict{String,Any}("path" => name)
        support_errors=Any[]
        try
            observation=if name=="support_lps"
                _with_support_error_events(support_errors) do
                    action()
                end
            else
                action()
            end
            record["observation"] = _experiment_json(observation)
            result[name] = true
        catch err
            err isa InterruptException && rethrow()
            record["error"] = sprint(showerror, err, catch_backtrace())
            result[name] = false
        finally
            if name=="support_lps"
                record["support_recovery_events"]=_experiment_support_error_records(support_errors;
                    sequence_origin="ledger_free_backend_support_errors")
                record["support_native_errors"]=length(support_errors)
                record["support_candidate_fallbacks"]=sum(length(_experiment_field(event,"support_fallback_attempts",Any[]))
                    for event in support_errors;init=0)
            end
        end
        record["elapsed_seconds"] = (time_ns() - started) / 1e9
        push!(result["records"], record)
    end
    result["elapsed_seconds"] = (time_ns() - began) / 1e9
    return result
end

function _experiment_warmup_record(task, measured)
    entry = first(measured.results)
    result = entry.result
    metrics = result === nothing ? Dict() : result.metrics
    getmetric(k, default=0) = _experiment_record_value(metrics, k, default)
    events = getmetric("model_calls_detail", Any[])
    fallback = count(e -> string(_experiment_record_value(e, "event", "")) == "fallback", events)
    all_events = Iterators.flatten((events, getmetric("support_calls_detail", Any[]),
        getmetric("trial_records", Any[])))
    precisions = [_experiment_record_value(e, "precision", 0) for e in all_events]
    maximum_precision = maximum(vcat([getmetric("max_precision", 0),getmetric("maximum_precision_used",0)], precisions))
    result isa SolverResult && (maximum_precision=max(maximum_precision,_experiment_maximum_precision(result)))
    return Dict{String,Any}("instance_key" => task["instance_key"], "instance" => task["instance"],
        "task_key" => task["key"], "phase" => "warmup", "copy_index" => 1,
        "setting" => task["setting"], "status" => (result === nothing ? "numerical_error" : string(result.flag)),
        "error" => entry.error, "updates" => (result === nothing ? 0 : result.iterations),
        "rejected_evaluations" => getmetric("f_evals_rejected"),
        "fallback_calls" => max(fallback, getmetric("fallback_calls"), getmetric("fallback_solves")),
        "precision_escalations" => getmetric("precision_escalations"), "maximum_precision" => maximum_precision,
        "support_native_errors"=>getmetric("support_native_errors",nothing),
        "support_candidate_fallbacks"=>getmetric("support_candidate_fallbacks",nothing),
        "support_recovery_events"=>_experiment_support_error_records(getmetric("support_calls_detail",Any[])),
        "outer_seconds" => measured.outer_seconds, "process_cpu_seconds" => measured.process_cpu_seconds,
        "allocated_bytes" => measured.allocated_bytes, "gc_seconds" => measured.gc_seconds,
        "cache_initial_state" => getmetric("cache_initial_state", nothing),
        "deadline_evidence_version" => getmetric("deadline_evidence_version", nothing),
        "deadline_overruns" => getmetric("deadline_overruns", nothing),
        "deadline_maxima" => getmetric("deadline_maxima", nothing),
        "compile_seconds" => measured.compile_seconds, "recompile_seconds" => measured.recompile_seconds,
        "mutable_state_discarded" => true, "maxiter" => 2, "time_limit" => 5.0, "inner_time_limit" => 5.0)
end

"""
    experiment_warmup!(; root, io, solve_fn=nothing, ...)

Warm every eligible setting at every structural (block,d,q,m), using dedicated
base-zero inputs, two updates and five-second warm-up caps. Backend fixtures
reach native Float64, BigFloat and support paths. Only compact observations
survive; all model states, ledgers, results and points are discarded.
Uncovered branches are explicitly recorded, without assigning their cause.
"""
function experiment_warmup!(; root=_experiment_root(), io=stdout, solve_fn=nothing,
        records=experiment_grid(; warmup=true), input_fn=_experiment_warmup_input,
        backend_fn=_experiment_backend_warmup, measure_fn=experiment_measure)
    began = time_ns()
    GC.enable(true)
    Base.cumulative_compile_timing(true)
    compile_before = Base.cumulative_compile_time_ns()
    backend_compilation = (UInt64(0), UInt64(0))
    backend = try
        _experiment_json(backend_fn())
    catch err
        err isa InterruptException && rethrow()
        Dict{String,Any}("error" => sprint(showerror, err, catch_backtrace()))
    finally
        backend_compilation = Base.cumulative_compile_time_ns() .- compile_before
        Base.cumulative_compile_timing(false)
    end
    backend["compile_seconds"] = Float64(backend_compilation[1]) / 1e9
    backend["recompile_seconds"] = Float64(backend_compilation[2]) / 1e9
    specs = _experiment_warmup_specs(records)
    observations = Dict{String,Any}[]
    expected = 0
    input_seconds = 0.0
    for spec in specs
        input_began = time_ns()
        problem, starts = input_fn(spec; root)
        input_seconds += (time_ns() - input_began) / 1e9
        isempty(starts) && throw(ArgumentError("warm-up archive has no starts"))
        for setting in experiment_settings()
            _experiment_eligible(spec, setting["id"]) || continue
            expected += 1
            task = _experiment_task(spec, setting["id"], :counting)
            config = experiment_configuration(task; warmup=true)
            measured = measure_fn(solve_fn === nothing ? _experiment_solve(task) : solve_fn,
                problem, first(starts), config; copies=1)
            push!(observations, _experiment_warmup_record(task, measured))
            println(io, "Warm-up $(length(observations)): $(setting["id"]) / $(spec["block"]) / ",
                "d=$(spec["d"]) q=$(spec["q"]) m=$(spec["m"])")
            flush(io)
            measured = nothing
        end
        problem = nothing; starts = nothing
    end
    observed = Dict{String,Any}(
        "native_float64" => get(backend, "native_float64", false) === true,
        "bigfloat_candidate" => get(backend, "bigfloat_candidate", false) === true,
        "support_lps" => get(backend, "support_lps", false) === true,
        "accepted_trials" => any(r -> r["updates"] > 0, observations),
        "rejected_trials" => any(r -> r["rejected_evaluations"] > 0, observations),
        "fallback_dispatch" => any(r -> r["fallback_calls"] > 0, observations),
        "precision_escalation" => any(r -> r["precision_escalations"] > 0, observations),
        "compilation" => backend["compile_seconds"] > 0 || backend["recompile_seconds"] > 0 ||
            any(r -> r["compile_seconds"] > 0 || r["recompile_seconds"] > 0, observations),
        "d2" => any(s -> s["d"] == 2, specs), "d5" => any(s -> s["d"] == 5, specs),
        "d10" => any(s -> s["d"] == 10, specs), "m5" => any(s -> s["m"] == 5, specs))
    coverage = Dict{String,Any}("observed" => observed,
        "uncovered" => sort!([k for (k, v) in observed if !v]),
        "expected_setting_sizes" => expected, "completed_setting_sizes" => length(observations),
        "size_groups" => length(specs), "state_policy" => "fresh per-run solver state; immutable input arrays shared")
    return Dict{String,Any}("elapsed_seconds" => (time_ns() - began) / 1e9,
        "backend" => backend, "records" => observations, "coverage" => coverage,
        "input_io_seconds" => input_seconds,
        "warmup_caps_only" => true, "gc_enabled" => true)
end
