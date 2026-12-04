const EXPERIMENT_VERSION="1.0.4"

function experiment_fingerprint(root,manifest_hash;scope="benchmark")
    Dict("version"=>EXPERIMENT_VERSION,"scope"=>scope,
        "source_sha256"=>_runtime_source_tree_hash(root),
        "manifest_sha256"=>bytes2hex(sha256(read(joinpath(root,"Manifest.toml")))),
        "inputs_sha256"=>string(manifest_hash),"settings"=>experiment_settings(),
        "comparisons"=>_experiment_json.(experiment_pairs()))
end

function _experiment_counter_summary(result)
    result===nothing && return Dict{String,Any}()
    m=result.metrics
    values=Dict{String,Any}(string(k)=>v for (k,v) in m if v isa Integer && !(v isa Bool) &&
        !startswith(string(k),"final_"))
    for k in keys(EvalLedger().counts)
        # Explicit zero denotes no recovery; missing counters remain unavailable.
        string(k) in _EXPERIMENT_SUPPORT_RECOVERY_COUNTS && continue
        get!(values,string(k),0)
    end
    # These counters are inserted lazily by the shared engines. Absence
    # therefore means no event occurred, rather than unavailable evidence.
    for k in (:coordinate_retries,:coordinate_retry_accepts,:g_lp_refinements,
            :assessment_skips,:assessment_reuses,:smooth_gradient_reuses,
            :beta_grad_evals,:parallel_transport_calls,:native_attempts,
            :p_rejected_models,:tr_unsuccessful,:liu_objective_increases,
            :f_evals_accepted,:g_evals_accepted_trials,:g_evals_rejected_trials,:r_trial_g_evals)
        get!(values,string(k),0)
    end
    values["model_inner_iters"]=get(m,:model_inner_iters,nothing)
    events=get(m,:model_calls_detail,Any[])
    values["fallback_calls"]=count(e->get(e,:event,nothing)==:fallback,events)
    values["continuation_calls"]=count(e->get(e,:event,nothing)==:continuation,events)
    values["maximum_precision"]=_experiment_maximum_precision(result)
    values["iterations"]=result.iterations
    values["f_evals"]=result.f_evals
    values
end

function _experiment_maximum_precision(result)
    result===nothing && return nothing
    precision=max(53,get(result.metrics,:maximum_precision_used,0))
    for name in (:model_calls_detail,:support_calls_detail,:trial_records)
        for record in get(result.metrics,name,Any[])
            precision=max(precision,get(record,:precision,53))
        end
    end
    for record in result.history
        precision=max(precision,get(record.values,:control_precision,53))
    end
    precision
end

function _experiment_result_parts(measured,task)
    summaries=Dict{String,Any}[]; histories=Any[]; models=Any[]; trials=Any[]; witnesses=Any[]
    scientific=Any[]
    for item in measured.results
        result=item.result; copy_index=item.copy_index
        row=Dict{String,Any}("copy_index"=>copy_index,"outer_seconds"=>item.outer_seconds,
            "process_cpu_seconds"=>item.process_cpu_seconds,"compile_seconds"=>item.compile_seconds,
            "recompile_seconds"=>item.recompile_seconds,"error"=>item.error)
        if result===nothing
            row["status"]="numerical_error"; row["iterations"]=0
            row["termination_reason"]=item.error
            merge!(row,_experiment_json(_unavailable_criticality_fields("engine returned no final point or certificate")))
            push!(summaries,row); continue
        end
        row["status"]=string(result.flag)
        merge!(row,_experiment_counter_summary(result))
        metrics=_experiment_json(result.metrics)
        logical=get(metrics,"model_problems_detail",Any[])
        for (name,kind,target) in (("model_calls_detail","model_event",models),
                ("model_problems_detail","model_problem",models),
                ("support_calls_detail","support_event",models),
                ("trial_records","trial",trials),("assessment_skip_records","skip",witnesses),
                ("tr_ratio_records","ratio",witnesses))
            for record in pop!(metrics,name,Any[])
                push!(target,merge(_experiment_json(record),Dict("copy_index"=>copy_index,"kind"=>kind)))
            end
        end
        history=Any[]
        for record in result.history
            h=merge(_experiment_json(record.values),Dict("k"=>record.k,
                "f_evals"=>record.f_evals,"elapsed"=>record.elapsed,"copy_index"=>copy_index))
            push!(history,h); push!(histories,h)
        end
        # Series are normalized once, rather than included in every run summary.
        for name in collect(keys(metrics))
            value=metrics[name]
            if value isa AbstractVector && name!="deadline_overruns"
                push!(witnesses,Dict("kind"=>"metric_series","name"=>name,"value"=>value,
                    "copy_index"=>copy_index))
                delete!(metrics,name)
            end
        end
        merge!(row,metrics)
        row["iterations"]=result.iterations; row["status"]=string(result.flag)
        row["x_final"]=Dict("s"=>result.x.s,"z"=>result.x.z)
        row["engine_primary_seconds"]=result.cpu_time
        row["engine_inclusive_seconds"]=get(metrics,"time_inclusive",item.outer_seconds)
        row["tolerance"]=1e-6
        row["gap_abs"]=task["gap_abs"]; row["gap_rel"]=task["gap_rel"]
        row["m"]=task["instance"]["m"]
        row["method"]=_experiment_setting(task["setting"])["method"]
        event_rows=filter(e->get(e,"copy_index",0)==copy_index && get(e,"kind","")=="model_event",models)
        row["fallback_calls"]=count(e->get(e,"event","")=="fallback",event_rows)
        row["continuation_calls"]=count(e->get(e,"event","")=="continuation",event_rows)
        row["maximum_precision"]=_experiment_maximum_precision(result)
        row["time_fallback"]=sum(max(0.0,get(e,"elapsed",0.0)-get(e,"certify_seconds",0.0))
            for e in event_rows if get(e,"event","")=="fallback" && get(e,"phase","")=="native";init=0.0)
        row["final_current_interval_available"]=get(row,"final_current_interval_available",
            get(row,"certificate_current",false))
        if !row["final_current_interval_available"]
            get!(row,"current_interval_reason","budget or termination before a current certified model")
        end
        skip_rows=[w for w in witnesses if get(w,"copy_index",0)==copy_index && get(w,"kind","")=="skip"]
        row["audit"]=experiment_audit(row;models=logical,skips=skip_rows,histories=history)
        if task["rate_mode"]
            row["rate_outcome"]=get(metrics,"rate_complete",false) ? "scheduled_completion" :
                get(metrics,"termination_reason","")=="certified exact zero" ? "certified_exact_stop" :
                "resource_or_numerical_termination"
        end
        push!(summaries,row)
    end
    unsuccessful=findfirst(r->r["status"]!="success",summaries)
    firstrow=copy(summaries[unsuccessful===nothing ? 1 : unsuccessful])
    _experiment_support_recovery_totals!(firstrow,summaries)
    deadline_winners=experiment_overrun_maxima(summaries)
    firstrow["deadline_evidence_version"]=1
    firstrow["deadline_overruns"]=[r for r in deadline_winners if r["scope"]=="backend_step"]
    firstrow["deadline_maxima"]=Dict(r["cap"]=>r for r in deadline_winners if r["scope"]=="phase")
    successful=[item.result for item in measured.results if
        item.result!==nothing && item.result.flag==:success]
    firstrow["successful_copies"]=length(successful)
    firstrow["copies_reproduce_counts"]=length(successful)<2 ? nothing :
        all(result->_experiment_counter_summary(result)==_experiment_counter_summary(first(successful)),successful)
    firstrow["copies"]=measured.copies
    firstrow["outer_total_seconds"]=measured.outer_total_seconds
    firstrow["outer_seconds"]=measured.outer_seconds
    firstrow["primary_seconds"]=measured.primary_seconds
    firstrow["inclusive_seconds"]=measured.inclusive_seconds
    firstrow["primary_total_seconds"]=measured.primary_seconds*measured.copies
    firstrow["inclusive_total_seconds"]=measured.inclusive_seconds*measured.copies
    firstrow["engine_primary_seconds"]=measured.engine_primary_seconds
    firstrow["engine_inclusive_seconds"]=measured.engine_inclusive_seconds
    firstrow["process_cpu_seconds"]=measured.process_cpu_seconds
    firstrow["compile_seconds"]=measured.compile_seconds
    firstrow["recompile_seconds"]=measured.recompile_seconds
    firstrow["allocated_bytes"]=measured.allocated_bytes; firstrow["gc_seconds"]=measured.gc_seconds
    firstrow["gc_included"]=true
    firstrow["time_assess"]=sum(get(r,"time_assess",0.0) for r in summaries)/measured.copies
    firstrow["time_certify"]=sum(get(r,"time_certify",0.0) for r in summaries)/measured.copies
    firstrow["time_fallback"]=sum(get(r,"time_fallback",0.0) for r in summaries)/measured.copies
    firstrow["cluster_id"]=get(task["instance"],"cluster_id",task["instance_key"])
    firstrow["pooled_cluster_id"]=get(task["instance"],"pooled_cluster_id",task["instance_key"])
    firstrow["stratum_id"]=_experiment_hash(Dict(k=>task["instance"][k] for k in ("d","q","m")))
    firstrow["block"]=task["instance"]["block"]
    (;summary=firstrow,histories,models,trials,witnesses,copies=summaries)
end

function _experiment_compare_counting!(parts,measured,baseline)
    checks=Bool[]
    for (copy,item) in zip(parts.copies,measured.results)
        reason=baseline===nothing ? "selected counting baseline unavailable" :
            string(_experiment_value(baseline,"status"))!="success" ? "counting baseline did not succeed" :
            item.result===nothing || item.result.flag!=:success ? "timed copy did not succeed" : nothing
        if reason===nothing
            counters=_experiment_counter_summary(item.result)
            matches=all(value==_experiment_value(baseline,key,nothing) for (key,value) in counters)
            copy["counting_counts_match"]=matches
            push!(checks,matches)
        else
            copy["counting_counts_match"]=nothing
            copy["counting_counts_reason"]=reason
        end
    end
    parts.summary["counting_checked_copies"]=length(checks)
    parts.summary["counting_counts_match"]=isempty(checks) ? nothing : all(checks)
    nothing
end

"""Execute persisted work, with one bounded immutable-data cache and atomic results."""
function experiment_execute!(db,tasks,session;loader,solve_fn=nothing,
        configuration_fn=experiment_configuration,counting=[],limit=typemax(Int),
        group_key=nothing,discard_first=false,checkpoint=nothing,io=stdout)
    experiment_save_work!(db,tasks)
    states=Dict(t["key"]=>t for t in experiment_work_status(db))
    selected=group_key===nothing ? tasks : filter(t->t["group_key"]==group_key,tasks)
    completed=0; skipped=0; cache_key=nothing; cached=nothing; data_seconds=0.0
    baselines=Dict(_experiment_slot(r)=>r for r in counting)
    groups=Dict{String,Any}()
    for task in selected
        completed>=limit && break
        if states[task["key"]]["state"]=="done"
            skipped+=1; continue
        end
        group=nothing
        if task["phase"]=="timing"
            group=get!(groups,task["group_key"]) do
                keys=[t["key"] for t in tasks if t["group_key"]==task["group_key"]]
                attempt_id=experiment_start_group!(db,task["group_key"],session,keys)
                if attempt_id!==nothing && discard_first
                    prepared=Dict{String,Any}[]
                    members=filter(t->t["group_key"]==task["group_key"] && t["replicate"]==1,tasks)
                    for (ordinal,member) in enumerate(members)
                        fresh=_experiment_task(member["instance"],member["setting"],Symbol("conditioning_$attempt_id");
                            start_id=member["start_id"],initialization=member["initialization"],beta=member["beta"],
                            gap_abs=member["gap_abs"],gap_rel=member["gap_rel"])
                        fresh["ordinal"]=ordinal
                        fresh["conditioning_group_attempt_id"]=attempt_id
                        fresh["excluded_from_reported_timings"]=true
                        push!(prepared,fresh)
                    end
                    experiment_execute!(db,prepared,session;loader,solve_fn,configuration_fn,io)
                end
                attempt_id
            end
            group===nothing && (skipped+=1;continue)
        end
        attempt=experiment_start_task!(db,task["key"],session;group_attempt=group)
        attempt===nothing && (skipped+=1;continue)
        input_key=(task["instance_key"],task["start_id"])
        input_read_seconds=0.0
        if cache_key!=input_key
            ts=time_ns(); cached=loader(task); input_read_seconds=(time_ns()-ts)/1e9
            data_seconds+=input_read_seconds
            cache_key=input_key
        end
        problem,point=cached
        config=configuration_fn(task)
        measured=experiment_measure(solve_fn===nothing ? _experiment_solve(task) : solve_fn,
            problem,point,config;copies=task["copies"])
        parts=_experiment_result_parts(measured,task)
        if task["rate_mode"]
            # Common postprocessing is outside the method clock and oracle ledger.
            ts=time_ns()
            constants=experiment_rate_constants(problem,point,config)
            parts.summary["rate_constants"]=constants
            parts.summary["rate_constants_seconds"]=(time_ns()-ts)/1e9
        end
        core=config isa ComparatorConfig ? config.core : config
        caps=Dict("time_limit"=>isfinite(core.time_limit) ? core.time_limit : nothing,
            "wall_cap_disabled"=>!isfinite(core.time_limit),"maxcalls"=>core.maxcalls,
            "maxiter"=>core.maxiter,"inner_time_limit"=>core.inner_time_limit)
        merge!(parts.summary,caps)
        for copy in parts.copies; merge!(copy,caps); end
        if task["phase"]=="timing"
            _experiment_compare_counting!(parts,measured,get(baselines,_experiment_slot(task),nothing))
        end
        parts.summary["data_io_seconds"]=input_read_seconds
        ts=time_ns()
        run_id=experiment_finish_task!(db,attempt,parts.summary;histories=parts.histories,models=parts.models,
            trials=parts.trials,witnesses=parts.witnesses,copies=parts.copies)
        write_seconds=(time_ns()-ts)/1e9
        SQLite.execute(db,"""CREATE TABLE IF NOT EXISTS experiment_io (
            run_id INTEGER PRIMARY KEY REFERENCES experiment_runs(run_id),write_seconds REAL NOT NULL)""")
        SQLite.execute(db,"INSERT INTO experiment_io VALUES (?,?)",(run_id,write_seconds))
        checkpoint===nothing || checkpoint(db)
        completed+=1
        println(io,"Saved $completed: $(task["setting"]) / $(task["instance"]["block"]) / ",
            "start $(task["start_id"]) / $(parts.summary["status"]); write_s=$write_seconds")
        flush(io)
    end
    (;completed,skipped,data_seconds)
end
