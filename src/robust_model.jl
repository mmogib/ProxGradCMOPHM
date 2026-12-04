"""Original smooth gradients and independent box/slab support sets."""
struct RobustModel{T}
    G::Matrix{T}
    h::Matrix{T}
    z::Vector{T}
    beta::T
    polytopes::Vector{SupportPolytope}
    exact_z::Vector{Rational{BigInt}}
    function RobustModel(G::AbstractMatrix{T},h::AbstractMatrix{T},z::AbstractVector{T},
            beta::T,polytopes;exact_z=_exact_rational.(_mid.(z))) where T
        size(G,2)==size(h,2)==length(polytopes) && size(h,1)==length(z) &&
            all(length(p.box)==length(z) for p in polytopes) || throw(DimensionMismatch("robust model"))
        _lower(beta)>0 || throw(ArgumentError("beta must be positive"))
        new{T}(Matrix(G),Matrix(h),Vector(z),beta,polytopes,exact_z)
    end
end
function _convert_model(data::RobustModel,C)
    RobustModel(C.(data.G),C.(data.h),C.(data.z),C(data.beta),data.polytopes;exact_z=data.exact_z)
end
function _robust_g(data,z,bits;ledger=nothing,phase=:model,goal=nothing)
    _support_values(data,z,bits;ledger,phase,goal)
end

"""Sparse perspective dual, with explicit aggregate variables and diagonal Hessian."""
function _compact_qp(data,g0;T=Float64,scaling=one(T),ledger=nothing)
    d,m=size(data.G); q=length(data.z); n=m+m*q+d+q; ne=1+d+q
    offsets=cumsum(vcat(0,[2(q+length(p.slabs)) for p in data.polytopes]))
    nr=ne+last(offsets); starts=Int[1]; indices=Int[]; values=T[]
    add(row,value)=begin
        if !iszero(value)
            push!(indices,row); push!(values,T(value))
        end
    end
    for i in 1:m
        _support_checkpoint(ledger)
        add(1,1)
        for j in 1:d; add(1+j,-data.G[j,i]/scaling); end
        for j in 1:q; add(1+d+j,-data.h[j,i]/scaling); end
        for (t,b) in enumerate(_support_rhs(data.polytopes[i]))
            add(ne+offsets[i]+t,-b)
        end
        push!(starts,length(values)+1)
    end
    for i in 1:m,j in 1:q
        _support_checkpoint(ledger)
        poly=data.polytopes[i]; p=length(poly.slabs); offset=ne+offsets[i]
        add(1+d+j,-inv(scaling))
        add(offset+j,1); add(offset+q+j,-1)
        for t in 1:p; add(offset+2q+t,poly.H[t,j]); end
        for t in 1:p; add(offset+2q+p+t,-poly.H[t,j]); end
        push!(starts,length(values)+1)
    end
    for j in 1:d+q
        add(1+j,1); push!(starts,length(values)+1)
    end
    A=SparseMatrixCSC(nr,n,starts,indices,values)
    objective_scale=T(data.beta)*scaling^2
    c=vcat(T.(g0)/objective_scale,repeat(-T.(data.z)/objective_scale,m),zeros(T,d+q))
    P=spdiagm(0=>vcat(zeros(T,m+m*q),ones(T,d+q)))
    rhs=zeros(T,nr); rhs[1]=1
    A,P,c,rhs,ne
end
function _compact_witness(data,point;T=Float64,bits=53,ledger=nothing,scaling=one(T))
    d,m=size(data.G); q=length(data.z); omega=_simplex(point[1:m])
    u=Vector[]
    for i in 1:m
        raw=iszero(omega[i]) ? zeros(T,q) :
            T.(_exact_rational.(point[m+(i-1)*q+1:m+i*q])./omega[i])
        push!(u,_repair_support(data.polytopes[i],raw;bits,ledger))
    end
    v=ProductDirection(-T(data.beta)*scaling*point[m+m*q+1:m+m*q+d],
        -T(data.beta)*scaling*point[m+m*q+d+1:end])
    v,omega,u
end
function _highs_compact_candidate(data,g0,seconds;ledger=nothing,diagnostics=nothing)
    deadline=time_ns()+UInt64(ceil(seconds*1e9))
    A,P,c,rhs,ne=_oracle_stage(()->_compact_qp(data,g0;ledger),ledger,:direction,:highs_assembly)
    # Scaling the objective by beta does not change its minimizer.
    ptr=HiGHS.Highs_create(); ptr==C_NULL && error("HiGHS allocation failed")
    I=HiGHS.HighsInt; n=size(A,2); nr=size(A,1)
    try
        _highs_check(HiGHS.Highs_setBoolOptionValue(ptr,"output_flag",0))
        _highs_check(HiGHS.Highs_setIntOptionValue(ptr,"threads",1))
        _highs_check(HiGHS.Highs_setDoubleOptionValue(ptr,"time_limit",Float64(seconds)))
        _highs_check(HiGHS.Highs_setDoubleOptionValue(ptr,"primal_feasibility_tolerance",1e-9))
        _highs_check(HiGHS.Highs_setDoubleOptionValue(ptr,"dual_feasibility_tolerance",1e-9))
        d,m=size(data.G)
        lower=fill(-Inf,n); upper=fill(Inf,n); lower[1:m].=0; upper[1:m].=1
        rowlower=fill(-Inf,nr); rowlower[1:ne]=rhs[1:ne]
        _oracle_stage(ledger,:direction,:highs_setup) do
            _highs_check(HiGHS.Highs_passLp(ptr,n,nr,nnz(A),1,1,0.0,c,lower,upper,
                rowlower,rhs,I.(A.colptr.-1),I.(A.rowval.-1),A.nzval))
            _highs_check(HiGHS.Highs_passHessian(ptr,n,nnz(P),1,I.(P.colptr.-1),
                I.(P.rowval.-1),P.nzval))
        end
        _support_checkpoint(ledger)
        _highs_check(HiGHS.Highs_setDoubleOptionValue(ptr,"time_limit",
            _support_remaining(ledger,deadline)))
        # A native solve error can still leave a useful finite candidate. Only
        # independent original-data certification decides whether it is usable.
        run_code=_oracle_highs_run(ptr,ledger,:direction;iteration_name="qp_iteration_count")
        native=Dict{Symbol,Any}(:native_run_code=>Int(run_code),
            :native_model_status=>Int(HiGHS.Highs_getModelStatus(ptr)),
            :inner_iters=>nothing,:native_inner_iters_available=>false)
        xx=fill(NaN,n)
        solution_code=HiGHS.Highs_getSolution(ptr,xx,zeros(n),zeros(nr),zeros(nr))
        native[:native_solution_code]=Int(solution_code)
        diagnostics!==nothing && merge!(diagnostics,native)
        ledger!==nothing && !isempty(ledger.model_events) && merge!(last(ledger.model_events),native)
        _highs_check(solution_code)
        all(isfinite,xx) || error("HiGHS returned no finite compact candidate (run code $run_code)")
        it=Ref{HiGHS.HighsInt}(0)
        iteration_code=HiGHS.Highs_getIntInfoValue(ptr,"qp_iteration_count",it)
        diagnostics!==nothing && (diagnostics[:native_iteration_info_code]=Int(iteration_code))
        diagnostics!==nothing && (diagnostics[:native_inner_iters_available]=iteration_code==0)
        diagnostics!==nothing && (diagnostics[:inner_iters]=iteration_code==0 ? Int(it[]) : nothing)
        ledger!==nothing && !isempty(ledger.model_events) &&
            (last(ledger.model_events)[:native_iteration_info_code]=Int(iteration_code))
        ledger!==nothing && !isempty(ledger.model_events) &&
            (last(ledger.model_events)[:native_inner_iters_available]=iteration_code==0)
        ledger!==nothing && !isempty(ledger.model_events) &&
            (last(ledger.model_events)[:inner_iters]=iteration_code==0 ? Int(it[]) : nothing)
        v,om,u=_compact_witness(data,xx;ledger)
        v,om,u,iteration_code==0 ? Int(it[]) : nothing
    finally
        HiGHS.Highs_destroy(ptr)
    end
end
function _clarabel_compact_candidate(data,g0,goal,seconds;ledger=nothing,T=BigFloat,diagnostics=nothing)
    deadline=time_ns()+UInt64(ceil(seconds*1e9))
    magnitude=max(T(1),maximum(abs,data.G),maximum(abs,data.h),
        maximum(maximum(abs,p.box) for p in data.polytopes))
    scaling=T(2)^ceil(Int,log2(magnitude))
    A,P,c,rhs,ne=_oracle_stage(()->_compact_qp(data,g0;T,scaling,ledger),ledger,
        :direction,:clarabel_assembly;precision=precision(T))
    # omega>=0 is explicit here; HiGHS uses variable bounds.
    m=size(data.G,2); n=size(A,2); nr=size(A,1)
    A=vcat(A,sparse(1:m,1:m,fill(-one(T),m),m,n)); rhs=vcat(rhs,zeros(T,m))
    scale=T(data.beta)*scaling^2
    native_goal=T==Float64 ? T(1e-10) : T("1e-16")
    tol=max(100eps(T),min(native_goal,T(goal)/(100scale)))
    tiny=max(eps(T)^2,tol^2)
    settings=Clarabel.Settings{T}(verbose=false,max_iter=500,max_threads=1,time_limit=Float64(seconds),
        tol_gap_abs=tol,tol_gap_rel=tol,tol_feas=tol,
        reduced_tol_gap_abs=tol,reduced_tol_gap_rel=tol,reduced_tol_feas=tol)
    if T==BigFloat
        settings.static_regularization_constant=tiny
        settings.static_regularization_proportional=eps(T)^2
        settings.dynamic_regularization_eps=tiny;settings.dynamic_regularization_delta=tol/100
        settings.iterative_refinement_reltol=tol/100;settings.iterative_refinement_abstol=tol/100
    end
    solver=Clarabel.Solver{T}()
    _oracle_clarabel_call(solver,ledger,:direction,:clarabel_setup;precision=precision(T)) do
        Clarabel.setup!(solver,P,c,A,rhs,
            [Clarabel.ZeroConeT(ne),Clarabel.NonnegativeConeT(nr-ne+m)],settings)
    end
    _support_checkpoint(ledger)
    solver.settings.time_limit=_support_remaining(ledger,deadline)
    sol=_oracle_clarabel_call(()->Clarabel.solve!(solver),solver,ledger,:direction,:clarabel_solve;precision=precision(T))
    native=Dict{Symbol,Any}(:native_backend=>T==Float64 ? :clarabel_compact_float64 : :clarabel_compact_bigfloat,
        :native_status=>string(sol.status),:native_solution_finite=>all(isfinite,sol.x),
        :native_inner_iters_available=>true,:inner_iters=>Int(sol.iterations),
        :coordinate_scale=>scaling,:candidate_tolerance=>tol)
    diagnostics!==nothing && merge!(diagnostics,native)
    ledger!==nothing && !isempty(ledger.model_events) && merge!(last(ledger.model_events),native)
    all(isfinite,sol.x) || error("nonfinite compact candidate: $(sol.status)")
    v,om,u=_compact_witness(data,sol.x;T,bits=precision(T),ledger,scaling)
    v,om,u,Int(sol.iterations)
end

_native_compact_candidate(data,g0,goal,seconds;ledger=nothing,diagnostics=nothing)=
    _clarabel_compact_candidate(data,g0,goal,seconds;ledger,diagnostics,T=Float64)

function certify_direction(data::RobustModel,v,omega;bits=128,ledger=nothing,witness=nothing)
    _oracle_stage(()->_certify_robust_direction(data,v,omega;bits,ledger,witness),
        ledger,:direction,:certify;precision=bits)
end
function _certify_robust_direction(data::RobustModel,v,omega;bits=128,ledger=nothing,witness=nothing)
    omega=_exact_rational.(omega)
    length(omega)==size(data.G,2) && length(v.xi)==size(data.G,1) &&
        length(v.w)==length(data.z) || throw(DimensionMismatch("robust certificate"))
    all(>=(0),omega) && sum(omega)==1 || throw(ArgumentError("infeasible simplex weights"))
    witness===nothing && throw(ArgumentError("robust dual witness required"))
    length(witness)==length(omega) || throw(DimensionMismatch("robust dual witness"))
    # LP work is measured separately from the model's interval verification.
    g0=_robust_g(data,data.exact_z,bits;ledger,phase=:model_base)
    zero_direction=all(iszero,v.xi) && all(iszero,v.w)
    ge=zero_direction ? g0 : _robust_g(data,data.exact_z+_exact_rational.(v.w),bits;
        ledger,phase=:model_endpoint)
    _begin_certificate_timing!(ledger)
    try
        interval_scope(bits) do C,T
            a=_convert_model(data,C); om=C.(omega); m=length(omega); q=length(data.z)
            u=[_repair_support(data.polytopes[i],witness[i];bits,ledger) for i in 1:m]
            G=[sum(om[i]*a.G[j,i] for i in 1:m) for j in axes(a.G,1)]
            b=[sum(om[i]*(a.h[j,i]+C(u[i][j])) for i in 1:m) for j in 1:q]
            us=[sum(om[i]*C(u[i][j]) for i in 1:m) for j in 1:q]
            dual=sum(C(data.exact_z[j])*us[j] for j in 1:q)-
                sum(om[i]*g0[i] for i in 1:m)-a.beta*(sum(_cert_square(t) for t in G)+
                    sum(_cert_square(t) for t in b))/C(2)
            L=_bounds(dual)[1]
            zero_direction && return L,BigFloat(0),BigFloat(0),fill((BigFloat(0),BigFloat(0)),m)
            delta=ge-g0; xi=C.(v.xi); w=C.(v.w)
            values=[_dot(a.G[:,i],xi)+_dot(a.h[:,i],w)+delta[i] for i in 1:m]
            Q=_interval_max(values)+(sum(_cert_square(t) for t in xi)+
                sum(_cert_square(t) for t in w))/(C(2)*a.beta)
            qlo,U=_bounds(Q)
            L,qlo,U,[_bounds(d) for d in delta]
        end
    finally
        _end_certificate_timing!(ledger)
    end
end
function solve_model(data::RobustModel;kwargs...)
    source=bits->interval_scope((C,T)->_convert_model(data,C),bits)
    _solve_robust_model(;oracle=source,kwargs...)
end
function _solve_robust_model(;oracle,gap_abs=1e-7,gap_rel=0.0,time_limit=120.0,
        max_precision=1024,ledger=nothing,native_candidate_fn=_native_compact_candidate)
    gap_abs>0 && gap_rel>=0 || throw(ArgumentError("invalid model tolerance"))
    own_ledger=ledger===nothing; ledger=own_ledger ? EvalLedger() : ledger
    began=time_ns(); previous_deadline=ledger.inner_deadline_ns
    ledger.inner_deadline_ns=min(previous_deadline,began+UInt64(ceil(time_limit*1e9)))
    ledger.support_max_precision=max_precision
    event=nothing; r=nothing
    deadline_scope=_begin_deadline_model!(ledger,time_limit;
        started_ns=_deadline_clock_origin(ledger.deadline_clock_ns,began))
    try
        event=_begin_model_call!(ledger)
        initial=_oracle_stage(()->oracle(53),ledger,:direction,:model_data)
        numeric=_oracle_stage(()->_convert_model(initial,x->Float64(_mid(x))),ledger,:direction,:model_assembly)
        ledger.support_gap=min(ledger.support_gap,Float64(gap_abs)/(64size(initial.G,2)))
        g0=_robust_g(initial,initial.exact_z,53;ledger,phase=:model_base)
        native_backend=:clarabel_compact_float64
        event[:native_backend]=native_backend
        local v,om,u,it
        try
            v,om,u,it=native_candidate_fn(numeric,Float64.(_mid.(g0)),gap_abs,
                _support_remaining(ledger,ledger.inner_deadline_ns);ledger)
        catch err
            (err isa InterruptException || err isa ModelBudgetError) && rethrow()
            # A feasible zero primal / box-interior dual seed preserves the
            # unchanged certified refinement/fallback path after native errors.
            event[:native_error]=sprint(showerror,err)
            event[:native_status]="candidate_error";event[:native_solution_finite]=false
            event[:native_inner_iters_available]=false
            v=ProductDirection(zeros(size(numeric.G,1)),zeros(length(numeric.z)))
            om=vcat(big(1)//big(1),fill(big(0)//big(1),size(numeric.G,2)-1))
            u=[zeros(length(numeric.z)) for _ in numeric.polytopes]
            it=nothing;native_backend=:native_unavailable
        end
        L,ql,U,delta=certify_direction(initial,v,om;bits=53,ledger,witness=u)
        if U>0
            v=ProductDirection(zeros(length(v.xi)),zeros(length(v.w)))
            L,ql,U,delta=certify_direction(initial,v,om;bits=53,ledger,witness=u)
        end
        merge!(event,Dict(:backend=>native_backend,:inner_iters=>it,:lower=>L,:upper=>U,
            :gap=>_gap(L,U),:status=>:candidate))
        r=ModelCertificate(v,L,U,ql,delta,om,53,_gap(L,U),:uncertified,native_backend,
            it,0,oracle,ledger,(time_ns()-began)/1e9,false,Float64(time_limit),[event],u)
        r.deadline_state=deadline_scope.state
        event!==nothing && _finalize_model_event!(event)
        for bits in (53,128,256,512,1024)
            bits>max_precision && break
            bits>53 && refine_certificate!(r,bits)
            _support_checkpoint(ledger)
            if r.lower<=0 && r.gap<=gap_abs && _relative_gap_ok(r.gap,r.upper,gap_rel)
                r.status=:certified; return r
            end
            if bits>=128
                event=_begin_model_call!(ledger;event=:fallback,bits)
                try
                    setprecision(BigFloat,bits) do
                        original=_oracle_stage(()->oracle(bits),ledger,:direction,:model_data;precision=bits)
                        precise=_oracle_stage(()->_convert_model(original,x->BigFloat(_mid(x))),
                            ledger,:direction,:model_assembly;precision=bits)
                        base=_robust_g(precise,precise.exact_z,bits;ledger,phase=:model_base)
                        vv,oo,uu,ii=_clarabel_compact_candidate(precise,BigFloat.(_mid.(base)),gap_abs,
                            _support_remaining(ledger,ledger.inner_deadline_ns);ledger)
                        original=_oracle_stage(()->oracle(bits),ledger,:direction,:model_data;precision=bits)
                        ll,qll,upper,dd=certify_direction(original,vv,oo;bits,ledger,witness=uu)
                        r.inner_iters=r.inner_iters===nothing ? nothing : r.inner_iters+ii
                        if upper<r.upper
                            r.direction=vv; r.omega=oo; r.witness=uu; r.value_lower=qll
                            r.upper=upper; r.deltas=dd; r.backend=:clarabel_compact_bigfloat
                        end
                        r.lower=max(r.lower,ll); r.gap=_gap(r.lower,r.upper)
                        merge!(event,Dict(:backend=>:clarabel_compact_bigfloat,:inner_iters=>ii,
                            :lower=>r.lower,:upper=>r.upper,:gap=>r.gap,:status=>:candidate))
                        push!(r.trace,event)
                    end
                finally
                    _finalize_model_event!(event)
                end
                _support_checkpoint(ledger)
                if r.lower<=0 && r.gap<=gap_abs && _relative_gap_ok(r.gap,r.upper,gap_rel)
                    r.status=:certified; return r
                end
            end
        end
        r.status=:fail_inner_certificate; r
    catch err
        err isa ModelBudgetError || rethrow()
        r===nothing && rethrow()
        r.status=err.status; r
    finally
        ledger.inner_deadline_ns=previous_deadline
        event!==nothing && _finalize_model_event!(event)
        r!==nothing && (r.elapsed=(time_ns()-began)/1e9)
        own_ledger && _close_support!(ledger)
        _end_deadline_model!(ledger,deadline_scope)
    end
end

"""Small, independent LP-dual epigraph QP; never a production value oracle."""
function robust_reference_candidate(data::RobustModel;time_limit=30.0)
    d,m=size(data.G); q=length(data.z)
    model=JuMP.Model(HiGHS.Optimizer); JuMP.set_silent(model)
    JuMP.set_optimizer_attribute(model,"threads",1)
    JuMP.set_optimizer_attribute(model,"time_limit",Float64(time_limit))
    JuMP.set_optimizer_attribute(model,"primal_feasibility_tolerance",1e-9)
    JuMP.set_optimizer_attribute(model,"dual_feasibility_tolerance",1e-9)
    JuMP.@variable(model,xi[1:d]); JuMP.@variable(model,w[1:q]); JuMP.@variable(model,t)
    g0=[solve_support(poly,data.exact_z;gap_abs=1e-12).lower for poly in data.polytopes]
    for i in 1:m
        A=_support_matrix(data.polytopes[i],Float64); rhs=_support_rhs(data.polytopes[i])
        pi=JuMP.@variable(model,[1:length(rhs)],lower_bound=0)
        JuMP.@constraint(model,[j=1:q],sum(A[k,j]*pi[k] for k in eachindex(rhs))==data.z[j]+w[j])
        JuMP.@constraint(model,sum(data.G[j,i]*xi[j] for j in 1:d)+
            sum(data.h[j,i]*w[j] for j in 1:q)+sum(rhs[k]*pi[k] for k in eachindex(rhs))-
            Float64(g0[i])<=t)
    end
    JuMP.@objective(model,Min,t+(sum(xi[j]^2 for j in 1:d)+sum(w[j]^2 for j in 1:q))/(2data.beta))
    JuMP.optimize!(model); JuMP.has_values(model) || error("reference QP returned no candidate")
    (value=JuMP.objective_value(model),direction=ProductDirection(JuMP.value.(xi),JuMP.value.(w)))
end
