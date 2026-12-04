"""Number of fresh executions fixed from a prior positive inclusive time."""
function experiment_batch_copies(seconds)
    seconds isa Real && isfinite(seconds) && seconds>0 ||
        throw(ArgumentError("a positive finite prior time is required"))
    seconds>=1 && return 1
    inv(seconds)<=typemax(Int) || throw(ArgumentError("prior time requires too many copies"))
    ceil(Int,inv(seconds))
end

function _experiment_cpu_seconds()
    if Sys.iswindows()
        creation=Ref{UInt64}(0); exited=Ref{UInt64}(0)
        kernel=Ref{UInt64}(0); user=Ref{UInt64}(0)
        process=ccall((:GetCurrentProcess,"kernel32"),Ptr{Cvoid},())
        ok=ccall((:GetProcessTimes,"kernel32"),Int32,
            (Ptr{Cvoid},Ref{UInt64},Ref{UInt64},Ref{UInt64},Ref{UInt64}),
            process,creation,exited,kernel,user)
        ok!=0 || error("cannot read process CPU time")
        return (kernel[]+user[])/1e7
    end
    # POSIX clock() returns process CPU time in microsecond clock ticks.
    Float64(ccall(:clock,Clong,()))/1e6
end

_experiment_compile_clock()=Base.cumulative_compile_time_ns()

# Preserve the first-read/reset boundary while identifying its clock domain to
# metadata observers. Unknown injected clocks are never subtracted from time_ns.
mutable struct _ExperimentEngineClock{F}
    clock::F
    started_ns::UInt64
    first::Bool
end
_ExperimentEngineClock(clock,started)=_ExperimentEngineClock(clock,UInt64(started),true)
function (clock::_ExperimentEngineClock)()
    if clock.first
        clock.first=false
        return clock.started_ns
    end
    clock.clock()
end
_deadline_clock_origin(clock::_ExperimentEngineClock,started)=
    clock.clock===time_ns ? UInt64(started) : nothing

"""Measure fresh solver states, sharing only immutable problem data between copies."""
function experiment_measure(solve_fn,problem,point,config;copies=1,clock=time_ns,
        cpu_clock=_experiment_cpu_seconds,compile_clock=_experiment_compile_clock)
    copies isa Integer && copies>0 || throw(ArgumentError("copies must be positive"))
    record_compilation=compile_clock===_experiment_compile_clock
    record_compilation && Base.cumulative_compile_timing(true)
    try
    results=NamedTuple[]
    began=clock(); cpu0=cpu_clock(); compilation0=compile_clock()
    statistics=Base.gc_num()
    for copy_index in 1:copies
        copy_began=clock(); copy_cpu=cpu_clock(); compile0=compile_clock()
        # Each engine allocates its own ledger, model/LP states and caches.
        # Input arrays remain shared and are never numerical warm starts.
        fresh_point=deepcopy(point); fresh_config=deepcopy(config)
        result=nothing; failure=nothing
        try
            if solve_fn===solve_p2 || solve_fn===solve_comparator
                engine_clock=_ExperimentEngineClock(clock,copy_began)
                # Preserve the configured cap while including state creation
                # in the engine's run deadline as well as the outer clock.
                result=solve_fn(problem,fresh_point;config=fresh_config,track=true,clock=engine_clock)
            else
                result=solve_fn(problem,fresh_point;config=fresh_config,track=true)
            end
        catch err
            err isa InterruptException && rethrow()
            failure=sprint(showerror,err,catch_backtrace())
        end
        elapsed=(clock()-copy_began)/1e9
        cpu=cpu_clock()-copy_cpu; compilation=compile_clock().-compile0
        push!(results,(;result,error=failure,copy_index,outer_seconds=elapsed,
            process_cpu_seconds=cpu,compile_seconds=Float64(compilation[1])/1e9,
            recompile_seconds=Float64(compilation[2])/1e9))
    end
    elapsed=(clock()-began)/1e9; cpu=cpu_clock()-cpu0
    compilation=compile_clock().-compilation0
    gc=Base.GC_Diff(Base.gc_num(),statistics)
    metric(key,default=0.0)=sum(r.result===nothing ? default :
        Float64(get(r.result.metrics,key,default)) for r in results)/copies
    assessment=metric(:time_assess)
    engine_primary=sum(r.result===nothing ? r.outer_seconds : r.result.cpu_time for r in results)/copies
    engine_inclusive=metric(:time_inclusive,elapsed/copies)
    (;copies=Int(copies),results,outer_total_seconds=elapsed,outer_seconds=elapsed/copies,
        primary_seconds=max(0.0,elapsed/copies-assessment),inclusive_seconds=elapsed/copies,
        engine_primary_seconds=engine_primary,engine_inclusive_seconds=engine_inclusive,
        process_cpu_seconds=cpu/copies,compile_seconds=Float64(compilation[1])/1e9/copies,
        recompile_seconds=Float64(compilation[2])/1e9/copies,
        allocated_bytes=gc.allocd,gc_seconds=gc.total_time/1e9,gc_included=true)
    finally
        record_compilation && Base.cumulative_compile_timing(false)
    end
end

function experiment_session_metadata(;purpose="benchmark")
    metadata=_experiment_json(runtime_environment())
    metadata["purpose"]=purpose
    metadata["hostname"]=get(ENV,"COMPUTERNAME",get(ENV,"HOSTNAME","unknown"))
    metadata["physical_memory_bytes"]=Sys.total_memory()
    metadata["power_plan"]=if Sys.iswindows()
        try
            strip(read(`powercfg /getactivescheme`,String))
        catch err
            throw(ArgumentError("cannot record active power plan: $(sprint(showerror,err))"))
        end
    else
        "platform-managed; record operator policy in session note"
    end
    metadata["compilation_clock"]="Julia cumulative compiler and recompilation nanoseconds"
    metadata["state_reset"]="fresh point/config and engine-owned ledger per copy; immutable data shared"
    metadata["clock_boundary"]="fresh per-run state through solver return; data reads and writes separate"
    metadata
end

function _experiment_setting(id)
    index=findfirst(s->s["id"]==id,experiment_settings())
    index===nothing && throw(ArgumentError("unknown benchmark setting: $id"))
    experiment_settings()[index]
end

function experiment_configuration(task;warmup=false)
    setting=_experiment_setting(task["setting"])
    robust=task["instance"]["block"]=="robust"
    kwargs=(control=Symbol(setting["control"]),beta_rule=Symbol(setting["beta_rule"]),
        beta=Float64(task["beta"]),initialization=Symbol(task["initialization"]),
        gap_abs=Float64(task["gap_abs"]),gap_rel=Float64(task["gap_rel"]),
        rate_mode=Bool(task["rate_mode"]),maxiter=warmup ? 2 : 2000,
        time_limit=warmup ? 5.0 : task["rate_mode"] ? Inf : robust ? 600.0 : 120.0,
        inner_time_limit=warmup ? 5.0 : robust ? 120.0 : 30.0)
    setting["method"]=="core" && return P2Config(;kwargs...)
    method=setting["method"]=="full_objective" ?
        (setting["beta_rule"]=="fixed" ? :R_fixed : :R_spectral) :
        setting["method"]=="parameter" ?
        (setting["beta_rule"]=="fixed" ? :P_fixed : :P_spectral) :
        setting["method"]=="lipschitz" ? :Liu : :TR
    ComparatorConfig(;method,kwargs...)
end

_experiment_solve(task)=_experiment_setting(task["setting"])["method"]=="core" ? solve_p2 : solve_comparator
