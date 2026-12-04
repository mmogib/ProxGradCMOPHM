"""An independently checked support LP witness in original input coordinates."""
mutable struct SupportCertificate
    lower::BigFloat
    upper::BigFloat
    primal::Vector
    multipliers::Vector{Rational{BigInt}}
    precision::Int
    status::Symbol
    backend::Symbol
    iterations::Union{Nothing,Int}
end

# Use the explicit IEEE integer-power operation for squared interval norms.
_cert_square(x::IA.Interval)=IA.pown(x,2)
_cert_square(x)=x*x

function _support_checkpoint(ledger)
    _check_budget(ledger)
    ledger!==nothing && time_ns()>=ledger.inner_deadline_ns &&
        throw(ModelBudgetError(:fail_inner_certificate,"cumulative inner time cap"))
    nothing
end
function _support_remaining(ledger,deadline)
    _support_checkpoint(ledger)
    limit=ledger===nothing ? deadline : min(deadline,ledger.inner_deadline_ns)
    sec=(Float64(limit)-Float64(time_ns()))/1e9
    sec>0 || throw(ModelBudgetError(:fail_inner_certificate,"support LP time cap"))
    sec
end

const _SUPPORT_ERROR_EVENTS_KEY=gensym(:support_error_events)
function _with_support_error_events(f,events::Vector)
    storage=task_local_storage()
    had_sink=haskey(storage,_SUPPORT_ERROR_EVENTS_KEY)
    previous=get(storage,_SUPPORT_ERROR_EVENTS_KEY,nothing)
    storage[_SUPPORT_ERROR_EVENTS_KEY]=events
    try
        f()
    finally
        if had_sink
            storage[_SUPPORT_ERROR_EVENTS_KEY]=previous
        else
            delete!(storage,_SUPPORT_ERROR_EVENTS_KEY)
        end
    end
end
function _record_support_error_event!(event)
    sink=get(task_local_storage(),_SUPPORT_ERROR_EVENTS_KEY,nothing)
    sink!==nothing && push!(sink,event)
    nothing
end
_support_rhs(poly)=vcat(poly.box,poly.box,poly.slabs,poly.slabs)
function _support_identity(poly)
    ctx=SHA.SHA2_256_CTX()
    SHA.update!(ctx,codeunits("support-box-slabs-v1:$(size(poly.H,1)):$(size(poly.H,2))\n"))
    for array in (poly.H,poly.box,poly.slabs)
        SHA.update!(ctx,reinterpret(UInt8,vec(array)))
    end
    bytes2hex(SHA.digest!(ctx))
end
function _support_rows(poly,u,C;ledger=nothing)
    q=length(poly.box); p=length(poly.slabs)
    a=C.(u); out=vcat(a,-a)
    for sign in (1,-1),t in 1:p
        _support_checkpoint(ledger)
        push!(out,C(sign)*sum(C(poly.H[t,j])*a[j] for j in 1:q))
    end
    out
end
function support_feasible(poly,u;bits=128,ledger=nothing)
    length(u)==length(poly.box) && all(isfinite,u) || return false
    interval_scope(bits) do C,T
        rows=_support_rows(poly,u,C;ledger); rhs=_support_rhs(poly)
        all(_upper(rows[t])<=_lower(C(rhs[t])) for t in eachindex(rhs))
    end
end
function _repair_support(poly,u;bits=128,ledger=nothing)
    length(u)==length(poly.box) || throw(DimensionMismatch("support primal"))
    all(isfinite,u) || return zeros(length(u))
    interval_scope(bits) do C,T
        point=T.(u)
        for _ in 1:5
            rows=_support_rows(poly,point,C;ledger); rhs=_support_rhs(poly)
            all(_upper(rows[t])<=_lower(C(rhs[t])) for t in eachindex(rhs)) && return point
            factor=big(1)//big(1)
            for t in eachindex(rhs)
                _upper(rows[t])>0 && (factor=min(factor,
                    _exact_rational(rhs[t])/_exact_rational(_upper(rows[t]))))
            end
            # A dyadic interior margin covers rounding of the scaled primal itself.
            factor=min(factor,1)*(1-big(1)//(big(2)^(bits-8)))
            point=T.(_exact_rational.(point).*factor)
        end
        zeros(T,length(u))
    end
end
function certify_support(poly,z,u,pi;bits=128,ledger=nothing)
    _oracle_stage(()->_certify_support_impl(poly,z,u,pi;bits,ledger),ledger,:support,:certify;precision=bits)
end
function _certify_support_impl(poly,z,u,pi;bits=128,ledger=nothing)
    length(z)==length(poly.box) && length(pi)==2(length(poly.box)+length(poly.slabs)) ||
        throw(DimensionMismatch("support certificate"))
    all(isfinite,z) && all(isfinite,pi) || throw(ArgumentError("nonfinite support data"))
    _begin_certificate_timing!(ledger)
    try
        point=_repair_support(poly,u;bits,ledger)
        multipliers=[max(big(0)//big(1),_exact_rational(a)) for a in pi]
        interval_scope(bits) do C,T
            q=length(z); p=length(poly.slabs); pp=C.(multipliers)
            residual=Vector{typeof(C(0))}(undef,q)
            for j in 1:q
                _support_checkpoint(ledger)
                at=pp[j]-pp[q+j]
                for t in 1:p
                    at+=C(poly.H[t,j])*(pp[2q+t]-pp[2q+p+t])
                end
                residual[j]=C(z[j])-at
            end
            # The actual stored box bounds imply this radius, regardless of nominal metadata.
            radius=sqrt(sum(_cert_square(C(a)) for a in poly.box))
            value=sum(C(z[j])*C(point[j]) for j in 1:q)
            upper=sum(C(b)*pp[t] for (t,b) in enumerate(_support_rhs(poly)))+
                radius*sqrt(sum(_cert_square(a) for a in residual))
            lo=max(BigFloat(0),_bounds(value)[1]); hi=_bounds(upper)[2]
            lo<=hi || throw(ModelBudgetError(:numerical_error,"inconsistent support certificate"))
            SupportCertificate(lo,hi,point,multipliers,bits,:uncertified,:audit,0)
        end
    finally
        _end_certificate_timing!(ledger)
    end
end

mutable struct _SupportLPState
    pointer::Ptr{Cvoid}
    q::Int
    p::Int
    identity::String
end
function _close_support!(state::_SupportLPState)
    state.pointer==C_NULL || HiGHS.Highs_destroy(state.pointer)
    state.pointer=C_NULL
    nothing
end
function _close_support!(ledger::EvalLedger)
    foreach(_close_support!,values(ledger.support_states)); empty!(ledger.support_states)
end
function _highs_check(code)
    code<0 && error("HiGHS API rejected model or option")
    nothing
end

# Support backend statistics are captured while the failed instance is still alive.
# Successful native calls retain their original API sequence.
mutable struct _SupportNativeError <: Exception
    message::String
    code::Union{Nothing,Int}
    stage::Symbol
    model_status::Union{Nothing,Int}
    diagnostic_reason::Union{Nothing,String}
    state_discarded::Bool
end
Base.showerror(io::IO,err::_SupportNativeError)=print(io,err.message)
function _support_native_error(err,ptr,stage;code=nothing)
    err isa _SupportNativeError && return err
    reasons=String[]
    code===nothing && push!(reasons,"native API return code unavailable: candidate raised an exception")
    status=if ptr==C_NULL
        push!(reasons,"native model status unavailable: no live HiGHS instance")
        nothing
    else
        try
            Int(HiGHS.Highs_getModelStatus(ptr))
        catch diagnostic_error
            diagnostic_error isa InterruptException && rethrow()
            push!(reasons,"native model status unavailable: $(sprint(showerror,diagnostic_error))")
            nothing
        end
    end
    _SupportNativeError(sprint(showerror,err),code===nothing ? nothing : Int(code),stage,status,
        isempty(reasons) ? nothing : join(reasons,"; "),false)
end
function _support_highs_check(code,ptr,stage)
    code<0 && throw(_support_native_error(ErrorException("HiGHS API rejected support candidate"),
        ptr,stage;code))
    nothing
end
function _discard_support_state!(poly,ledger)
    ledger===nothing && return false
    state=pop!(ledger.support_states,poly.H,nothing)
    state===nothing && return false
    _close_support!(state)
    true
end
function _support_lp_state(poly;ledger=nothing)
    _oracle_stage(()->_support_lp_state_impl(poly),ledger,:support,:highs_assembly)
end
function _support_lp_state_impl(poly)
    q=length(poly.box); p=length(poly.slabs); I=HiGHS.HighsInt
    ptr=HiGHS.Highs_create()
    ptr==C_NULL && throw(_support_native_error(ErrorException("HiGHS allocation failed"),ptr,:highs_create))
    state=_SupportLPState(ptr,q,p,_support_identity(poly)); finalizer(_close_support!,state)
    try
        _support_highs_check(HiGHS.Highs_setBoolOptionValue(ptr,"output_flag",0),ptr,:highs_output_flag)
        _support_highs_check(HiGHS.Highs_setIntOptionValue(ptr,"threads",1),ptr,:highs_threads)
        _support_highs_check(HiGHS.Highs_setStringOptionValue(ptr,"solver","ipm"),ptr,:highs_solver)
        _support_highs_check(HiGHS.Highs_setStringOptionValue(ptr,"run_crossover","on"),ptr,:highs_run_crossover)
        _support_highs_check(HiGHS.Highs_setDoubleOptionValue(ptr,"ipm_optimality_tolerance",1e-12),
            ptr,:highs_ipm_optimality_tolerance)
        _support_highs_check(HiGHS.Highs_setDoubleOptionValue(ptr,"primal_feasibility_tolerance",1e-9),
            ptr,:highs_primal_feasibility_tolerance)
        _support_highs_check(HiGHS.Highs_setDoubleOptionValue(ptr,"dual_feasibility_tolerance",1e-9),
            ptr,:highs_dual_feasibility_tolerance)
        starts=I[0]; indices=I[]; vals=Float64[]
        sizehint!(indices,2p*q); sizehint!(vals,2p*q)
        for j in 1:q
            for sign in (1,-1),t in 1:p
                push!(indices,I((sign==1 ? 0 : p)+t-1)); push!(vals,sign*poly.H[t,j])
            end
            push!(starts,I(length(vals)))
        end
        _support_highs_check(HiGHS.Highs_passLp(ptr,q,2p,length(vals),1,1,0.0,
            zeros(q),-poly.box,poly.box,fill(-Inf,2p),vcat(poly.slabs,poly.slabs),
            starts,indices,vals),ptr,:highs_pass_lp)
        state
    catch err
        if err isa InterruptException || err isa ModelBudgetError
            _close_support!(state); rethrow()
        end
        failure=_support_native_error(err,ptr,:highs_assembly)
        _close_support!(state); failure.state_discarded=true
        throw(failure)
    end
end
function _highs_support_candidate(poly,z,seconds;ledger=nothing)
    length(z)==length(poly.box) || throw(DimensionMismatch("support point"))
    all(isfinite,z) || throw(ArgumentError("nonfinite support point"))
    deadline=time_ns()+UInt64(ceil(seconds*1e9))
    state=ledger===nothing ? _support_lp_state(poly) :
        get!(() -> _support_lp_state(poly;ledger),ledger.support_states,poly.H)
    if state.pointer==C_NULL || state.identity!=_support_identity(poly)
        _close_support!(state); state=_support_lp_state(poly;ledger)
        ledger!==nothing && (ledger.support_states[poly.H]=state)
    end
    ptr=state.pointer; q=state.q; p=state.p; stage=:highs_setup
    try
        _oracle_stage(ledger,:support,:highs_setup) do
        _support_highs_check(HiGHS.Highs_setDoubleOptionValue(ptr,"time_limit",Float64(seconds)),
            ptr,:highs_time_limit)
        _support_highs_check(HiGHS.Highs_changeColsCostByRange(ptr,0,q-1,-Float64.(z)),
            ptr,:highs_change_costs)
        _support_checkpoint(ledger)
        _support_highs_check(HiGHS.Highs_setDoubleOptionValue(ptr,"time_limit",
            _support_remaining(ledger,deadline)),ptr,:highs_time_limit)
        # HiGHS clocks accumulate across runs on the same warm LP instance.
        _support_highs_check(HiGHS.Highs_zeroAllClocks(ptr),ptr,:highs_zero_clocks)
        end
        _count!(ledger,:g_lp_solves)
        stage=:highs_run
        run_fn=ledger===nothing || ledger.support_highs_run_fn===nothing ?
            _oracle_highs_run : ledger.support_highs_run_fn
        _support_highs_check(run_fn(ptr,ledger,:support),ptr,stage)
        stage=:highs_iteration_info
        native_info=_highs_lp_iteration_info(ptr)
        if ledger!==nothing && !isempty(ledger.support_events)
            merge!(last(ledger.support_events),Dict(:native_lp_solver=>:ipm,
                :native_iteration_counts=>native_info.counts,:native_iteration_codes=>native_info.codes,
                :native_model_status=>Int(HiGHS.Highs_getModelStatus(ptr))))
        end
        u=zeros(q); cd=zeros(q); rv=zeros(2p); rd=zeros(2p)
        stage=:highs_get_solution
        _support_highs_check(HiGHS.Highs_getSolution(ptr,u,cd,rv,rd),ptr,stage)
        pi=vcat(max.(-cd,0),max.(cd,0),max.(-rd,0))
        all(isfinite,u) && all(isfinite,pi) || throw(ArgumentError("nonfinite native support witness"))
        u,pi,native_info.total
    catch err
        (err isa InterruptException || err isa ModelBudgetError) && rethrow()
        failure=_support_native_error(err,ptr,stage)
        _close_support!(state); failure.state_discarded=true
        ledger!==nothing && pop!(ledger.support_states,poly.H,nothing)
        throw(failure)
    finally
        ledger===nothing && _close_support!(state)
    end
end
function _support_matrix(poly,::Type{T}) where T
    q=length(poly.box); p=length(poly.slabs)
    vcat(sparse(Matrix{T}(I,q,q)),-sparse(Matrix{T}(I,q,q)),sparse(T.(poly.H)),-sparse(T.(poly.H)))
end
function _clarabel_support_candidate(poly,z,goal,seconds;ledger=nothing)
    deadline=time_ns()+UInt64(ceil(seconds*1e9))
    T=BigFloat; q=length(z)
    A=_oracle_stage(()->_support_matrix(poly,T),ledger,:support,:clarabel_assembly;precision=precision(T))
    n=size(A,1)
    mag=max(T(1),maximum(abs,T.(z))); tol=max(100eps(T),min(T("1e-15"),T(goal)/(100mag)))
    tiny=max(eps(T)^2,tol^2)
    settings=Clarabel.Settings{T}(verbose=false,max_iter=500,max_threads=1,
        time_limit=Float64(seconds),tol_gap_abs=tol,tol_gap_rel=tol,tol_feas=tol,
        reduced_tol_gap_abs=tol,reduced_tol_gap_rel=tol,reduced_tol_feas=tol,
        static_regularization_constant=tiny,static_regularization_proportional=eps(T)^2,
        dynamic_regularization_eps=tiny,dynamic_regularization_delta=tol/100,
        iterative_refinement_abstol=tol/100,iterative_refinement_reltol=tol/100)
    solver=Clarabel.Solver{T}()
    _oracle_clarabel_call(solver,ledger,:support,:clarabel_setup;precision=precision(T)) do
        Clarabel.setup!(solver,spzeros(T,q,q),-T.(z)/mag,A,T.(_support_rhs(poly)),
            [Clarabel.NonnegativeConeT(n)],settings)
    end
    _support_checkpoint(ledger)
    solver.settings.time_limit=_support_remaining(ledger,deadline)
    _count!(ledger,:g_lp_solves)
    sol=_oracle_clarabel_call(()->Clarabel.solve!(solver),solver,ledger,:support,:clarabel_solve;precision=precision(T))
    sol.x,mag*sol.z,Int(sol.iterations)
end

function _recover_support_candidate(poly,z,goal,bits,deadline,prior,event;ledger=nothing)
    # Count actual candidate invocations only, after the original deadline check.
    seconds=_support_remaining(ledger,deadline)
    began=time_ns()
    attempt=Dict{Symbol,Any}(:precision=>bits,:backend=>:clarabel_bigfloat,:status=>:started,
        :candidate_seconds=>0.0)
    push!(event[:support_fallback_attempts],attempt)
    event[:fallback_taken]=true; event[:fallback_backend]=:clarabel_bigfloat
    event[:backend]=:clarabel_bigfloat; event[:precision]=bits
    _count!(ledger,:support_candidate_fallbacks)
    try
        candidate_began=time_ns()
        u,pi,_=try
            _clarabel_support_candidate(poly,z,goal,seconds;ledger)
        finally
            attempt[:candidate_seconds]=(time_ns()-candidate_began)/1e9
        end
        result=certify_support(poly,z,u,pi;bits,ledger)
        if prior!==nothing
            result.lower=max(result.lower,prior.lower); result.upper=min(result.upper,prior.upper)
        end
        # Failed native iteration work is unavailable, so a total is not invented.
        result.backend=:clarabel_bigfloat; result.iterations=nothing
        attempt[:status]=_gap(result.lower,result.upper)<=goal ? :certified : :uncertified
        u,pi,result
    catch err
        attempt[:status]=:failed; attempt[:error]=sprint(showerror,err)
        rethrow()
    finally
        attempt[:elapsed_seconds]=(time_ns()-began)/1e9
    end
end
function solve_support(poly,z;gap_abs=1e-10,max_precision=1024,time_limit=120.0,
        ledger=nothing,phase=:model,require_witness=true)
    length(z)==length(poly.box) || throw(DimensionMismatch("support point"))
    all(isfinite,z) || throw(ArgumentError("nonfinite support point"))
    _support_checkpoint(ledger)
    phase==:trial && throw(ArgumentError("support values at rejected trials are forbidden"))
    isfinite(gap_abs) && gap_abs>0 && isfinite(time_limit) && time_limit>0 ||
        throw(ArgumentError("invalid support tolerance or time cap"))
    zz=_exact_rational.(z); key=(_support_identity(poly),Tuple(zz))
    _count!(ledger,:g_requests)
    cached=ledger===nothing ? nothing : get(ledger.support_cache,key,nothing)
    if cached!==nothing
        _count!(ledger,:g_cache_hits)
        _support_checkpoint(ledger)
        _gap(cached.lower,cached.upper)<=gap_abs &&
            (!require_witness || !isempty(cached.primal)) && return cached
    else
        _count!(ledger,:g_evals)
        ledger!==nothing && ledger.penalty_hook!==nothing && ledger.penalty_hook(phase,z)
    end
    began=time_ns(); deadline=began+UInt64(ceil(time_limit*1e9))
    event=Dict{Symbol,Any}(:phase=>phase,:precision=>53,:backend=>:highs,:status=>:started,
        :point_hash=>bytes2hex(sha256(join(string.(zz),","))))
    ledger!==nothing && push!(ledger.support_events,event)
    try
        if all(iszero,zz)
            r=SupportCertificate(BigFloat(0),BigFloat(0),zeros(length(z)),
                fill(big(0)//big(1),2(length(z)+length(poly.slabs))),53,:certified,:zero,0)
            ledger!==nothing && (ledger.support_cache[key]=r)
            merge!(event,Dict(:status=>:certified,:backend=>:zero,:lower=>r.lower,:upper=>r.upper))
            return r
        end
        native_failed=false; have_witness=true
        u=pi=it=nothing
        try
            u,pi,it=(cached===nothing || isempty(cached.primal)) ? _highs_support_candidate(poly,z,
                _support_remaining(ledger,deadline);ledger) : (cached.primal,cached.multipliers,0)
        catch err
            (err isa InterruptException || err isa ModelBudgetError) && rethrow()
            discarded=_discard_support_state!(poly,ledger)
            failure=err isa _SupportNativeError ? err :
                _support_native_error(err,C_NULL,:highs_candidate)
            _count!(ledger,:support_native_errors)
            merge!(event,Dict(:native_error=>sprint(showerror,failure),
                :native_error_code=>failure.code,:native_error_stage=>failure.stage,
                :native_model_status=>failure.model_status,
                :native_state_discarded=>discarded || failure.state_discarded,
                :fallback_taken=>false,:fallback_backend=>nothing,
                :support_fallback_attempts=>Dict{Symbol,Any}[]))
            failure.diagnostic_reason!==nothing &&
                (event[:native_diagnostic_reason]=failure.diagnostic_reason)
            native_failed=true; have_witness=false
            _support_remaining(ledger,deadline)
        end
        r=cached
        for bits in (53,128,256,512,1024)
            bits>max_precision && break
            native_failed && bits==53 && continue
            _support_remaining(ledger,deadline)
            if bits>53
                _count!(ledger,:g_lp_refinements); _count!(ledger,:precision_escalations)
            end
            if have_witness
                a=certify_support(poly,zz,u,pi;bits,ledger)
                a.backend=native_failed ? :clarabel_bigfloat : :highs; a.iterations=it
                if r!==nothing
                    a.lower=max(a.lower,r.lower); a.upper=min(a.upper,r.upper)
                end
                r=a
                if _gap(r.lower,r.upper)<=gap_abs
                    r.status=:certified; break
                end
            end
            if bits>=128
                setprecision(BigFloat,bits) do
                    if native_failed
                        u,pi,r=_recover_support_candidate(poly,zz,gap_abs,bits,deadline,r,event;ledger)
                        have_witness=true
                    else
                        u,pi,ii=_clarabel_support_candidate(poly,zz,gap_abs,
                            _support_remaining(ledger,deadline);ledger)
                        it=it===nothing ? nothing : it+ii
                        b=certify_support(poly,zz,u,pi;bits,ledger)
                        b.lower=max(b.lower,r.lower); b.upper=min(b.upper,r.upper)
                        b.backend=:clarabel_bigfloat; b.iterations=it; r=b
                    end
                end
                if _gap(r.lower,r.upper)<=gap_abs
                    r.status=:certified; break
                end
            end
        end
        _support_remaining(ledger,deadline)
        native_failed && !have_witness &&
            throw(ModelBudgetError(:fail_inner_certificate,"support LP gap unresolved"))
        r.status==:certified || throw(ModelBudgetError(:fail_inner_certificate,"support LP gap unresolved"))
        # Old points need scalar enclosures for control-history reevaluation.
        # Retaining all LP multiplier vectors would grow with facets * iterations.
        ledger!==nothing && (ledger.support_cache[key]=SupportCertificate(r.lower,r.upper,
            Float64[],Rational{BigInt}[],r.precision,r.status,r.backend,r.iterations))
        merge!(event,Dict(:status=>r.status,:backend=>r.backend,:precision=>r.precision,
            :lower=>r.lower,:upper=>r.upper,:iterations=>r.iterations))
        r
    finally
        sec=(time_ns()-began)/1e9; event[:elapsed]=sec
        get(event,:status,:started)==:started && (event[:status]=:failed)
        ledger!==nothing && (ledger.support_seconds+=sec)
        ledger===nothing && haskey(event,:native_error) && _record_support_error_event!(event)
    end
end
function _support_values(prob,z,bits;ledger=nothing,phase=:model,goal=nothing)
    base_gap=goal===nothing ? (ledger===nothing ? 1e-10 : ledger.support_gap) : goal
    # Arithmetic escalation must also reduce the uncertainty from endpoint LPs.
    gap=ldexp(Float64(base_gap),-max(0,(bits-53)÷4))
    cap=ledger===nothing ? 1024 : ledger.support_max_precision
    certs=[solve_support(poly,z;gap_abs=gap,max_precision=cap,ledger,phase,require_witness=false)
        for poly in prob.polytopes]
    interval_scope(bits) do C,T
        [IA.interval(T,r.lower,r.upper) for r in certs]
    end
end
