# Optional backend statistics scopes. No budget checks or numerical work are added.
function _oracle_stage(f,ledger,kind,step;precision=53)
    ledger===nothing && return f()
    tracing=ledger.oracle_trace!==nothing
    began=time_ns(); deadline=ledger.inner_deadline_ns
    row=Dict{Symbol,Any}(:sequence=>tracing ? length(ledger.oracle_trace)+1 : nothing,:kind=>kind,
        :step=>step,:precision=>precision,:status=>:started,
        :model_context=>copy(ledger.model_context),
        :support_sequence=>kind==:support ? length(ledger.support_events) : nothing)
    tracing && push!(ledger.oracle_trace,row)
    try
        result=f(); row[:status]=:complete; result
    catch err
        row[:status]=:failed
        tracing && (row[:error]=sprint(showerror,err))
        rethrow()
    finally
        ended=time_ns(); row[:elapsed]=(ended-began)/1e9
        row[:inner_deadline_overshoot_seconds]=deadline==typemax(UInt64) ? nothing :
            max(0.0,(Float64(ended)-Float64(deadline))/1e9)
        backend=startswith(string(step),"highs") ? :highs :
            startswith(string(step),"clarabel") ? (precision>64 ? :clarabel_bigfloat : :clarabel_float64) :
            step==:certify ? :interval : startswith(string(step),"breakpoint") ?
                (precision>64 ? :breakpoint_bigfloat : :breakpoint) : :host
        _observe_deadline!(ledger;backend,step,precision,kind,status=row[:status])
    end
end

function _oracle_clarabel_call(f,solver,ledger,kind,step;precision=53)
    (ledger===nothing || ledger.oracle_trace===nothing) &&
        return _oracle_stage(f,ledger,kind,step;precision)
    sequence=length(ledger.oracle_trace)+1
    try
        _oracle_stage(f,ledger,kind,step;precision)
    finally
        row=ledger.oracle_trace[sequence]
        try
            row[:clarabel_timers]=Clarabel.TimerOutputs.todict(solver.timers)
            if isdefined(solver,:info)
                row[:native_iterations]=Int(solver.info.iterations)
                row[:native_status]=string(solver.info.status)
            end
        catch err
            # Diagnostic metadata must not replace the numerical exception.
            row[:clarabel_timing_reason]=sprint(showerror,err)
        end
    end
end

function _highs_lp_iteration_info(ptr)
    counts=Dict{Symbol,Union{Nothing,Int}}();codes=Dict{Symbol,Int}()
    for name in (:ipm,:simplex,:crossover)
        value=Ref{HiGHS.HighsInt}(0)
        code=HiGHS.Highs_getIntInfoValue(ptr,"$(name)_iteration_count",value)
        codes[name]=Int(code);counts[name]=code==0 ? Int(value[]) : nothing
    end
    total=any(isnothing,values(counts)) ? nothing : sum(values(counts))
    (;counts,codes,total)
end

function _oracle_highs_log_check(code,ptr,kind,stage)
    kind==:support ? _support_highs_check(code,ptr,stage) : _highs_check(code)
end
function _oracle_highs_run(ptr,ledger,kind;iteration_name="simplex_iteration_count")
    logpath=nothing
    if ledger!==nothing && ledger.oracle_trace!==nothing && ledger.oracle_log_dir!==nothing
        mkpath(ledger.oracle_log_dir)
        logpath=joinpath(ledger.oracle_log_dir,"$(kind)_$(length(ledger.oracle_trace)+1).log")
        _oracle_highs_log_check(HiGHS.Highs_setStringOptionValue(ptr,"log_file",logpath),
            ptr,kind,:highs_log_file)
        _oracle_highs_log_check(HiGHS.Highs_setBoolOptionValue(ptr,"log_to_console",0),
            ptr,kind,:highs_log_to_console)
        _oracle_highs_log_check(HiGHS.Highs_setBoolOptionValue(ptr,"output_flag",1),
            ptr,kind,:highs_log_output_flag)
    end
    result=_oracle_stage(()->HiGHS.Highs_run(ptr),ledger,kind,:highs_run)
    if ledger!==nothing && ledger.oracle_trace!==nothing
        row=last(ledger.oracle_trace); iterations=Ref{HiGHS.HighsInt}(0)
        code=HiGHS.Highs_getIntInfoValue(ptr,iteration_name,iterations)
        merge!(row,Dict(:native_run_code=>Int(result),
            :native_model_status=>Int(HiGHS.Highs_getModelStatus(ptr)),
            :native_runtime=>HiGHS.Highs_getRunTime(ptr),
            :native_iterations=>code==0 ? Int(iterations[]) : nothing,
            :presolve_seconds=>nothing,:solve_seconds=>nothing,
            :native_timing_reason=>"run includes presolve/solve/postsolve; see native log or separate presolve probe",
            :native_log=>logpath===nothing ? nothing : basename(logpath)))
        if kind in (:support,:support_probe)
            info=_highs_lp_iteration_info(ptr)
            row[:native_lp_solver]=:ipm
            row[:native_iteration_counts]=info.counts
            row[:native_iteration_codes]=info.codes
            row[:native_iterations]=info.total
        end
    end
    result
end
