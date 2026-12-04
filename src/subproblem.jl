struct L1Model{T}
    G::Matrix{T}
    h::Matrix{T}
    penalty::Matrix{T}
    z::Vector{T}
    beta::T
    exact_z::Union{Nothing,Vector{Rational{BigInt}}}
    exact_penalty::Union{Nothing,Matrix{Rational{BigInt}}}
    function L1Model(G::AbstractMatrix{T},h::AbstractMatrix{T},
            penalty::AbstractMatrix{T},z::AbstractVector{T},beta::T;
            exact_z=nothing,exact_penalty=nothing) where T
        size(G,2)==size(h,2)==size(penalty,2) && size(h)==size(penalty) &&
            length(z)==size(h,1) || throw(DimensionMismatch("model shapes"))
        _lower(beta)>0 || throw(ArgumentError("beta must be positive"))
        all(v->_lower(v)>=0,penalty) || throw(ArgumentError("negative penalty"))
        if exact_z===nothing && !(T <: IA.Interval)
            exact_z=_exact_rational.(z); exact_penalty=_exact_rational.(penalty)
        end
        new{T}(Matrix(G),Matrix(h),Matrix(penalty),Vector(z),beta,exact_z,exact_penalty)
    end
end
function _convert_model(data,C)
    L1Model(C.(data.G),C.(data.h),C.(data.penalty),C.(data.z),C(data.beta);
        exact_z=data.exact_z,exact_penalty=data.exact_penalty)
end
function model_value(data,xi,w)
    m=size(data.G,2); z1=data.z+w
    maximum(_dot(data.G[:,i],xi)+_dot(data.h[:,i],w)+
        sum(data.penalty[j,i]*(abs(z1[j])-abs(data.z[j])) for j in eachindex(w))
        for i in 1:m)+(_sq(xi)+_sq(w))/(data.beta+data.beta)
end
function _simplex(raw)
    a=[max(_exact_rational(_mid(x)),0) for x in raw]
    s=sum(a)
    iszero(s) ? vcat([big(1)//big(1)],fill(big(0)//big(1),length(a)-1)) : a./s
end
function _weighted_candidate(data,omega; T=Float64)
    R=Rational{BigInt}; beta=_exact_rational(data.beta)
    G=[sum(omega[i]*_exact_rational(data.G[j,i]) for i in eachindex(omega)) for j in axes(data.G,1)]
    h=[sum(omega[i]*_exact_rational(data.h[j,i]) for i in eachindex(omega)) for j in axes(data.h,1)]
    lam=[sum(omega[i]*_exact_rational(data.penalty[j,i]) for i in eachindex(omega)) for j in axes(data.h,1)]
    w=R[]
    for j in eachindex(h)
        z=_exact_rational(data.z[j]); a=z-beta*h[j]; t=beta*lam[j]
        push!(w,sign(a)*max(abs(a)-t,0)-z)
    end
    ProductDirection(T.(-beta*G),T.(w))
end

"""Finite rational event sweep of the two-objective rounded-coefficient dual."""
function _breakpoint_candidate(data;T=Float64)
    R=Rational{BigInt}; b=_exact_rational(data.beta)
    G=_exact_rational.(data.G); h=_exact_rational.(data.h)
    l=_exact_rational.(data.penalty); z=_exact_rational.(data.z)
    dg=G[:,1]-G[:,2]; dh=h[:,1]-h[:,2]; dl=l[:,1]-l[:,2]
    events=Dict{R,Vector{Int}}(R(0)=>Int[],R(1)=>Int[])
    for j in eachindex(z),sgn in (-1,1)
        a=z[j]-b*h[j,2]-sgn*b*l[j,2]
        slope=-b*(dh[j]+sgn*dl[j])
        if !iszero(slope)
            t=-a/slope
            0<t<1 && push!(get!(events,t,Int[]),j)
        end
    end
    knots=sort!(collect(keys(events)))
    function piece(j,t)
        aj=z[j]-b*(h[j,2]+t*dh[j]); threshold=b*(l[j,2]+t*dl[j])
        sg=aj>threshold ? 1 : aj < -threshold ? -1 : 0
        if sg==0
            return dh[j]*(-z[j])-dl[j]*abs(z[j]),R(0)
        end
        w0=-b*(h[j,2]+sg*l[j,2]); w1=-b*(dh[j]+sg*dl[j])
        return dh[j]*w0+dl[j]*(sg*(z[j]+w0)-abs(z[j])),
               (dh[j]+sg*dl[j])*w1
    end
    mid0=(knots[1]+knots[2])/2
    pieces=[piece(j,mid0) for j in eachindex(z)]
    intercept=-b*_dot(dg,G[:,2])+sum(p[1] for p in pieces)
    slope=-b*_sq(dg)+sum(p[2] for p in pieces)
    chosen=R(1); found=false
    for k in 1:length(knots)-1
        lo,hi=knots[k],knots[k+1]
        if k>1
            for j in unique(events[lo])
                old=pieces[j]; new=piece(j,(lo+hi)/2)
                intercept+=new[1]-old[1]; slope+=new[2]-old[2]; pieces[j]=new
            end
        end
        if intercept+slope*lo<=0
            chosen=lo; found=true; break
        elseif slope<0 && intercept+slope*hi<=0
            chosen=clamp(-intercept/slope,lo,hi); found=true; break
        end
    end
    omega=R[chosen,1-chosen]
    _weighted_candidate(data,omega;T),omega,length(knots)-1
end

function _l1_highs_model(data,seconds;legacy=false,log_path=nothing,ledger=nothing)
    d,m=size(data.G); q=length(data.z)
    model=_oracle_stage(ledger,:direction,:highs_setup) do
        legacy ? JuMP.Model(HiGHS.Optimizer) : JuMP.direct_model(HiGHS.Optimizer())
    end
    JuMP.set_silent(model)
    JuMP.set_optimizer_attribute(model,"threads",1)
    JuMP.set_optimizer_attribute(model,"time_limit",Float64(seconds))
    JuMP.set_optimizer_attribute(model,"primal_feasibility_tolerance",1e-9)
    JuMP.set_optimizer_attribute(model,"dual_feasibility_tolerance",1e-9)
    if log_path!==nothing
        JuMP.set_optimizer_attribute(model,"output_flag",true)
        JuMP.set_optimizer_attribute(model,"log_to_console",false)
        JuMP.set_optimizer_attribute(model,"log_file",abspath(log_path))
    end
    JuMP.@variable(model,xi[1:d])
    JuMP.@variable(model,w[1:q])
    JuMP.@variable(model,s[1:q])
    JuMP.@variable(model,t)
    JuMP.@constraint(model,[j=1:q],s[j]>=data.z[j]+w[j])
    JuMP.@constraint(model,[j=1:q],s[j]>=-data.z[j]-w[j])
    g0=[sum(data.penalty[j,i]*abs(data.z[j]) for j in 1:q) for i in 1:m]
    rows=JuMP.@constraint(model,[i=1:m],
        sum(data.G[j,i]*xi[j] for j in 1:d)+sum(data.h[j,i]*w[j] for j in 1:q)+
        sum(data.penalty[j,i]*s[j] for j in 1:q)-g0[i]<=t)
    JuMP.@objective(model,Min,t+(sum(xi[j]^2 for j in 1:d)+sum(w[j]^2 for j in 1:q))/(2data.beta))
    (;model,xi,w,rows)
end

"""Repair only the witness; independent original-data bounds decide acceptance."""
function _l1_native_candidate(data,primal,dual)
    d,m=size(data.G); q=length(data.z)
    have_primal=primal!==nothing && length(primal)==d+q && all(isfinite,primal)
    have_dual=dual!==nothing && length(dual)==m && all(isfinite,dual)
    omega=have_dual ? _simplex(-dual) : fill(big(1)//big(m),m)
    if !have_primal && !have_dual
        return ProductDirection(zeros(d),zeros(q)),omega,:zero_seed
    end
    polished=_weighted_candidate(data,omega)
    if !have_primal
        return polished,omega,:native_dual
    end
    v=ProductDirection(primal[1:d],primal[d+1:end])
    if all(isfinite,polished.xi) && all(isfinite,polished.w) &&
            model_value(data,polished.xi,polished.w)<=model_value(data,v.xi,v.w)
        v=polished
    end
    v,omega,have_dual ? :native_primal_dual : :native_primal
end

function _l1_highs_info!(diagnostics,backend)
    for key in ("primal_solution_status","dual_solution_status","qp_iteration_count",
            "num_primal_infeasibilities","num_dual_infeasibilities")
        value=Ref{HiGHS.HighsInt}(0)
        code=HiGHS.Highs_getIntInfoValue(backend,key,value)
        diagnostics[Symbol("native_",key,"_code")]=Int(code)
        diagnostics[Symbol("native_",key)]=code==0 ? Int(value[]) : nothing
    end
    for key in ("max_primal_infeasibility","max_dual_infeasibility")
        value=Ref{Cdouble}(NaN)
        code=HiGHS.Highs_getDoubleInfoValue(backend,key,value)
        diagnostics[Symbol("native_",key,"_code")]=Int(code)
        diagnostics[Symbol("native_",key)]=code==0 && isfinite(value[]) ? value[] : nothing
    end
    available=diagnostics[:native_qp_iteration_count_code]==0
    diagnostics[:native_iteration_info_code]=diagnostics[:native_qp_iteration_count_code]
    diagnostics[:native_inner_iters_available]=available
    available ? diagnostics[:native_qp_iteration_count] : nothing
end

function _highs_candidate(data,time_limit=30.0;diagnostics=Dict{Symbol,Any}(),
        run_fn=HiGHS.Highs_run,legacy=false,log_path=nothing,ledger=nothing)
    start=time_ns()
    qp=_oracle_stage(()->_l1_highs_model(data,time_limit;legacy,log_path,ledger),
        ledger,:direction,:highs_assembly)
    model=qp.model
    # The pinned MOI wrapper retries a failed Highs_run after clearSolver,
    # discarding its first iterate. One direct native call preserves that iterate
    # and keeps one shared deadline. The optional MOI adapter retains wrapper behavior.
    backend=legacy ? nothing : JuMP.unsafe_backend(model)
    try
        remaining=time_limit-(time_ns()-start)/1e9
        diagnostics[:native_mode]=legacy ? :legacy_jump : :single_native_call
        diagnostics[:native_run_code]=nothing
        if remaining>0
            JuMP.set_optimizer_attribute(model,"time_limit",Float64(remaining))
            try
                if legacy
                    _oracle_stage(()->JuMP.optimize!(model),ledger,:direction,:highs_run)
                else
                    diagnostics[:native_run_code]=Int(_oracle_stage(()->run_fn(backend),ledger,:direction,:highs_run))
                end
            catch err
                err isa InterruptException && rethrow()
                err isa ModelBudgetError && rethrow()
                diagnostics[:native_exception]=sprint(showerror,err)
            end
        else
            diagnostics[:native_budget_exhausted]=true
        end
        backend=JuMP.unsafe_backend(model)
        if legacy
            diagnostics[:legacy_has_values]=JuMP.has_values(model)
            diagnostics[:legacy_has_duals]=JuMP.has_duals(model)
            diagnostics[:legacy_termination_status]=string(JuMP.termination_status(model))
        end
        diagnostics[:native_model_status]=Int(HiGHS.Highs_getModelStatus(backend))
        n=Int(HiGHS.Highs_getNumCol(backend)); nr=Int(HiGHS.Highs_getNumRow(backend))
        xx=fill(NaN,n); yy=fill(NaN,nr)
        code=HiGHS.Highs_getSolution(backend,xx,fill(NaN,n),fill(NaN,nr),yy)
        diagnostics[:native_solution_code]=Int(code)
        iters=_l1_highs_info!(diagnostics,backend)
        columns=[HiGHS.column(backend,JuMP.optimizer_index(v))+1 for v in vcat(qp.xi,qp.w)]
        rows=[HiGHS.row(backend,JuMP.optimizer_index(c))+1 for c in qp.rows]
        primal=code==0 ? xx[columns] : nothing
        dual=code==0 ? yy[rows] : nothing
        diagnostics[:native_finite_primal]=primal!==nothing && all(isfinite,primal)
        diagnostics[:native_finite_dual]=dual!==nothing && all(isfinite,dual)
        v,omega,source=_l1_native_candidate(data,primal,dual)
        diagnostics[:candidate_source]=source
        diagnostics[:native_seconds]=(time_ns()-start)/1e9
        v,omega,iters
    finally
        # Release the backend log handle before its caller reads the file.
        log_path!==nothing && JuMP.set_optimizer_attribute(model,"log_file","")
    end
end

function _l1_candidate(candidate,data,seconds,diagnostics,ledger)
    candidate===_highs_candidate && return candidate(data,seconds;diagnostics,ledger)
    _oracle_stage(()->candidate(data,seconds;diagnostics),ledger,:direction,:native_candidate)
end

"""Power-of-two coordinates v=a*u leave the objective a times this model."""
function _l1_rescaling(data::L1Model{Float64})
    a=ldexp(1.0,exponent(data.beta))
    a==1.0 && return nothing
    z=data.z./a; beta=data.beta/a
    all(isfinite,z) && isfinite(beta) && beta>0 && all(z.*a .==data.z) || return nothing
    (;model=L1Model(data.G,data.h,data.penalty,z,beta),scale=a)
end

function _clarabel_candidate(data,goal,time_limit=30.0;ledger=nothing)
    start=time_ns()
    original,data,d,m,q,nr,scaling,P,c,A,rhs,tol,tiny=_oracle_stage(ledger,:direction,:clarabel_assembly;
            precision=precision(BigFloat)) do
    # A power-of-two change of variables keeps absolute accuracy meaningful for large gradients.
    magnitude=max(BigFloat(1),maximum(abs,data.G),maximum(abs,data.h),
        maximum(abs,data.z),maximum(abs,data.penalty))
    scaling=BigFloat(2)^ceil(Int,log2(magnitude))
    original=data
    data=L1Model(data.G/scaling,data.h/scaling,data.penalty/scaling,
        data.z/scaling,data.beta)
    d,m=size(data.G); q=length(data.z); n=d+2q+1; nr=2q+m
    T=BigFloat
    P=spdiagm(0=>vcat(fill(inv(data.beta),d+q),zeros(T,q+1)))
    c=zeros(T,n); c[end]=1
    A=spzeros(T,nr,n); rhs=zeros(T,nr)
    for j in 1:q
        A[j,d+j]=1; A[j,d+q+j]=-1; rhs[j]=-data.z[j]
        A[q+j,d+j]=-1; A[q+j,d+q+j]=-1; rhs[q+j]=data.z[j]
    end
    for i in 1:m
        A[2q+i,1:d]=data.G[:,i]
        A[2q+i,d+1:d+q]=data.h[:,i]
        A[2q+i,d+q+1:d+2q]=data.penalty[:,i]
        A[2q+i,end]=-1
        rhs[2q+i]=sum(data.penalty[j,i]*abs(data.z[j]) for j in 1:q)
    end
    tol=max(100eps(T),min(T("1e-14"),T(goal)/(100scaling^2)))
    tiny=max(eps(T)^2,tol^2)
    (original,data,d,m,q,nr,scaling,P,c,A,rhs,tol,tiny)
    end
    T=BigFloat
    settings=Clarabel.Settings{T}(verbose=false,
        tol_gap_abs=tol,tol_gap_rel=tol,tol_feas=tol,max_iter=500,
        reduced_tol_gap_abs=tol,reduced_tol_gap_rel=tol,reduced_tol_feas=tol,
        static_regularization_constant=tiny,static_regularization_proportional=eps(T)^2,
        dynamic_regularization_eps=tiny,dynamic_regularization_delta=tol/100,
        iterative_refinement_reltol=tol/100,iterative_refinement_abstol=tol/100,
        max_threads=1,time_limit=Float64(time_limit))
    solver=Clarabel.Solver{T}()
    _oracle_clarabel_call(solver,ledger,:direction,:clarabel_setup;precision=precision(T)) do
        Clarabel.setup!(solver,P,c,A,rhs,[Clarabel.NonnegativeConeT(nr)],settings)
    end
    remaining=time_limit-(time_ns()-start)/1e9
    remaining>0 || throw(ModelBudgetError(:fail_inner_certificate,"inner certificate time limit"))
    solver.settings.time_limit=Float64(remaining)
    sol=_oracle_clarabel_call(()->Clarabel.solve!(solver),solver,ledger,:direction,:clarabel_solve;
        precision=precision(T))
    all(isfinite,sol.x) && all(isfinite,sol.z) ||
        throw(ModelBudgetError(:fail_inner_certificate,"nonfinite BigFloat candidate"))
    v=ProductDirection(scaling*sol.x[1:d],scaling*sol.x[d+1:d+q])
    omega=_simplex(sol.z[2q+1:end])
    polished=_weighted_candidate(original,omega;T)
    model_value(original,polished.xi,polished.w)<model_value(original,v.xi,v.w) && (v=polished)
    v,omega,Int(sol.iterations)
end

mutable struct ModelCertificate
    direction::ProductDirection
    lower::BigFloat
    upper::BigFloat
    value_lower::BigFloat
    deltas::Vector{Tuple{BigFloat,BigFloat}}
    omega::Vector{Rational{BigInt}}
    precision::Int
    gap::BigFloat
    status::Symbol
    backend::Symbol
    inner_iters::Union{Nothing,Int}
    continuations::Int
    oracle::Function
    ledger::Union{Nothing,EvalLedger}
    elapsed::Float64
    finalized::Bool
    time_limit::Float64
    trace::Vector{Dict{Symbol,Any}}
    witness::Any
    deadline_state::Any
end
ModelCertificate(args::Vararg{Any,18})=ModelCertificate(args...,nothing,nothing)
ModelCertificate(args::Vararg{Any,19})=ModelCertificate(args...,nothing)
function _gap(lo,hi)
    setprecision(BigFloat,max(precision(lo),precision(hi),128)) do
        setrounding(BigFloat,RoundUp) do
            hi-lo
        end
    end
end
_relative_gap_ok(gap,upper,relative)=relative==0 || (upper<0 &&
    _exact_rational(gap)<=_exact_rational(relative)*(-_exact_rational(upper)))

function certify_direction(data,v,omega;bits=128,ledger=nothing,witness=nothing)
    _oracle_stage(()->_certify_l1_direction(data,v,omega;bits,ledger,witness),
        ledger,:direction,:certify;precision=bits)
end
function _certify_l1_direction(data,v,omega;bits=128,ledger=nothing,witness=nothing)
    omega=_exact_rational.(omega)
    all(>=(0),omega) && sum(omega)==1 || throw(ArgumentError("infeasible simplex weights"))
    _begin_certificate_timing!(ledger)
    try
    interval_scope(bits) do C,T
        a=_convert_model(data,C); om=C.(omega)
        m=size(a.G,2); q=length(a.z)
        G=[sum(om[i]*a.G[j,i] for i in 1:m) for j in axes(a.G,1)]
        h=[sum(om[i]*a.h[j,i] for i in 1:m) for j in 1:q]
        lam=[sum(om[i]*a.penalty[j,i] for i in 1:m) for j in 1:q]
        exact=a.exact_z!==nothing && a.exact_penalty!==nothing
        g0=exact ? C.(_exact_penalty_values(a.exact_penalty,a.exact_z;ledger,phase=:model_base)) :
            [sum(a.penalty[j,i]*abs(a.z[j]) for j in 1:q) for i in 1:m]
        if !exact
            _count!(ledger,:g_evals,2m)
            ledger!==nothing && ledger.penalty_hook!==nothing &&
                (ledger.penalty_hook(:model_base,a.z);
                 ledger.penalty_hook(:model_endpoint,a.z+C.(v.w)))
        end
        # Moreau's coordinate value, with a safe hull when an active branch is uncertain.
        flat=zero(C(0))
        for j in 1:q
            z=a.z[j]; aa=z-a.beta*h[j]; th=a.beta*lam[j]
            plus=lam[j]*z-a.beta*(h[j]+lam[j])^2/C(2)
            minus=-lam[j]*z-a.beta*(h[j]-lam[j])^2/C(2)
            kink=z^2/(C(2)*a.beta)-h[j]*z
            if _lower(aa-th)>0
                flat+=plus
            elseif _upper(aa+th)<0
                flat+=minus
            elseif _lower(aa+th)>=0 && _upper(aa-th)<=0
                flat+=kink
            else
                vals=Any[kink]
                _upper(aa-th)>=0 && push!(vals,plus)
                _lower(aa+th)<=0 && push!(vals,minus)
                flat+=IA.interval(T,minimum(_lower,vals),maximum(_upper,vals))
            end
        end
        dual=-a.beta*_sq(G)/C(2)+flat-sum(om[i]*g0[i] for i in 1:m)
        L=_bounds(dual)[1]
        if all(iszero,v.xi) && all(iszero,v.w)
            return L,BigFloat(0),BigFloat(0),fill((BigFloat(0),BigFloat(0)),m)
        end
        xi=C.(v.xi); w=C.(v.w)
        delta=if exact
            gb=_exact_penalty_values(a.exact_penalty,a.exact_z;ledger,phase=:model_base)
            ge=_exact_penalty_values(a.exact_penalty,a.exact_z+_exact_rational.(v.w);
                ledger,phase=:model_endpoint)
            C.(ge-gb)
        else
            [sum(a.penalty[j,i]*(abs(a.z[j]+w[j])-abs(a.z[j])) for j in 1:q) for i in 1:m]
        end
        Q=_interval_max([_dot(a.G[:,i],xi)+_dot(a.h[:,i],w)+delta[i] for i in 1:m])+
            (_sq(xi)+_sq(w))/(C(2)*a.beta)
        qlo,qhi=_bounds(Q)
        L,qlo,qhi,[_bounds(d) for d in delta]
    end
    finally
        _end_certificate_timing!(ledger)
    end
end

function refine_certificate!(r::ModelCertificate,bits)
    bits>r.precision || return r
    r.elapsed<r.time_limit || throw(ModelBudgetError(:fail_inner_certificate,"inner certificate time limit"))
    context=Dict(k=>r.trace[1][k] for k in (:k,:phase,:beta,:problem_id) if haskey(r.trace[1],k))
    event=_begin_model_call!(r.ledger;event=:continuation,bits,context)
    start=time_ns()
    origin=r.ledger===nothing ? nothing : _deadline_clock_origin(r.ledger.deadline_clock_ns,start)
    deadline_scope=_begin_deadline_model!(r.ledger,r.time_limit;state=r.deadline_state,started_ns=origin)
    previous_deadline=r.ledger===nothing ? typemax(UInt64) : r.ledger.inner_deadline_ns
    r.ledger!==nothing && (r.ledger.inner_deadline_ns=min(previous_deadline,
        start+UInt64(ceil(max(0.0,r.time_limit-r.elapsed)*1e9))))
    try
    _count!(r.ledger,:certificate_continuations)
    _count!(r.ledger,:precision_escalations)
    data=_oracle_stage(()->r.oracle(bits),r.ledger,:direction,:model_data;precision=bits)
    L,qlo,U,delta=certify_direction(data,r.direction,r.omega;bits,ledger=r.ledger,witness=r.witness)
    r.lower=max(r.lower,L); r.upper=min(r.upper,U); r.value_lower=max(r.value_lower,qlo)
    r.deltas=delta; r.precision=bits; r.gap=_gap(r.lower,r.upper)
    r.continuations+=1
    merge!(event,Dict(:event=>:continuation,:precision=>bits,
        :lower=>r.lower,:upper=>r.upper,:gap=>r.gap,
        :inner_iters=>0,:status=>:refined))
    push!(r.trace,event)
    _check_budget(r.ledger)
    r.elapsed+(time_ns()-start)/1e9<=r.time_limit ||
        throw(ModelBudgetError(:fail_inner_certificate,"inner certificate time limit"))
    r
    finally
        sec=(time_ns()-start)/1e9
        r.ledger!==nothing && (r.ledger.inner_deadline_ns=previous_deadline)
        r.elapsed+=sec
        r.finalized && r.ledger!==nothing && (r.ledger.extra_refine_seconds+=sec)
        _finalize_model_event!(event)
        _end_deadline_model!(r.ledger,deadline_scope)
    end
end

function solve_model(data::Union{L1Model,Nothing};gap_abs=1e-7,gap_rel=0.0,time_limit=30.0,
        max_precision=1024,ledger=nothing,oracle=nothing,native_candidate_fn=_highs_candidate)
    gap_abs>0 && gap_rel>=0 || throw(ArgumentError("invalid model tolerance"))
    data===nothing && oracle===nothing && throw(ArgumentError("model data or oracle required"))
    source=oracle===nothing ? bits->interval_scope((C,T)->_convert_model(data,C),bits) : oracle
    start=time_ns(); event=_begin_model_call!(ledger)
    origin=ledger===nothing ? nothing : _deadline_clock_origin(ledger.deadline_clock_ns,start)
    deadline_scope=_begin_deadline_model!(ledger,time_limit;started_ns=origin)
    try
    initial=_oracle_stage(()->source(53),ledger,:direction,:model_data)
    numeric=_oracle_stage(()->_convert_model(initial,x->Float64(_mid(x))),ledger,:direction,:model_assembly)
    m=size(numeric.G,2); backend=m<=2 ? :breakpoint : :highs
    v,omega,iters = m<=2 ? _oracle_stage(ledger,:direction,:breakpoint_solve) do
        m==1 ? (_weighted_candidate(numeric,[big(1)//big(1)]),[big(1)//big(1)],1) : _breakpoint_candidate(numeric)
    end : _l1_candidate(native_candidate_fn,numeric,max(0.0,time_limit-(time_ns()-start)/1e9),event,ledger)
    event[:inner_iters]=iters; event[:backend]=backend
    L,qlo,U,delta=certify_direction(initial,v,omega;bits=53,ledger)
    if U>0
        zero_v=ProductDirection(zeros(length(v.xi)),zeros(length(v.w)))
        zL,zq,zU,zd=certify_direction(initial,zero_v,omega;bits=53,ledger)
        U=zU; qlo=zq; delta=zd; v=zero_v; L=max(L,zL)
    end
    merge!(event,Dict{Symbol,Any}(:event=>:generator,:precision=>53,:elapsed=>(time_ns()-start)/1e9,
            :inner_iters=>iters,:lower=>L,:upper=>U,
            :gap=>_gap(L,U),:status=>:candidate))
    r=ModelCertificate(v,L,U,qlo,delta,omega,53,_gap(L,U),:uncertified,backend,
        iters,0,source,ledger,(time_ns()-start)/1e9,false,Float64(time_limit),[event])
    r.deadline_state=deadline_scope.state
    _finalize_model_event!(event)
    try
    for bits in (53,128,256,512,1024)
        bits>max_precision && break
        bits!=53 && refine_certificate!(r,bits)
        elapsed=(time_ns()-start)/1e9
        _check_budget(ledger)
        if elapsed>=time_limit
            r.status=:fail_inner_certificate; return r
        end
        relative_ok=_relative_gap_ok(r.gap,r.upper,gap_rel)
        if r.lower<=0 && r.gap<=gap_abs && relative_ok
            r.status=:certified; r.elapsed=elapsed; return r
        end
        # Retry the same model in exact power-of-two coordinates once when
        # either certificate gap fails. Original-data bounds remain decisive.
        rescaling=bits==128 && m>2 && (r.gap>gap_abs || !relative_ok) ?
            _l1_rescaling(numeric) : nothing
        if rescaling!==nothing
            event=_begin_model_call!(ledger;event=:fallback,bits)
            _count!(ledger,:coordinate_retries)
            merge!(event,Dict(:backend=>:highs_rescaled,
                :coordinate_scale=>rescaling.scale,:candidate_precision=>53,
                :candidate_reason=>r.gap>gap_abs ? :absolute_gap : :relative_gap,
                :certificate_accepted=>false,:inner_iters=>0))
            fallback_start=time_ns()
            try
                remaining=time_limit-(time_ns()-start)/1e9
                remaining>0 || throw(ModelBudgetError(:fail_inner_certificate,"inner certificate time limit"))
                event[:inner_iters]=nothing
                unit,oo,ii=_l1_candidate(native_candidate_fn,rescaling.model,remaining,event,ledger)
                event[:inner_iters]=ii
                r.inner_iters=r.inner_iters===nothing || ii===nothing ? nothing : r.inner_iters+ii
                vv=ProductDirection(rescaling.scale.*unit.xi,rescaling.scale.*unit.w)
                original=_oracle_stage(()->source(bits),ledger,:direction,:model_data;precision=bits)
                ll,ql,uu,dd=certify_direction(original,vv,oo;bits,ledger)
                if uu<r.upper
                    r.direction=vv; r.omega=oo; r.value_lower=ql; r.upper=uu; r.deltas=dd
                    r.backend=:highs_rescaled
                end
                r.lower=max(r.lower,ll); r.gap=_gap(r.lower,r.upper)
                merge!(event,Dict(:lower=>r.lower,:upper=>r.upper,:gap=>r.gap,:status=>:candidate))
            catch err
                event[:inner_iters]===nothing && (r.inner_iters=nothing)
                err isa InterruptException && rethrow()
                err isa ModelBudgetError && rethrow()
                event[:status]=:candidate_error; event[:error]=sprint(showerror,err)
            finally
                r.elapsed=(time_ns()-start)/1e9
                event[:elapsed]=(time_ns()-fallback_start)/1e9
                push!(r.trace,event); _finalize_model_event!(event)
            end
            _check_budget(ledger)
            r.elapsed<time_limit || (r.status=:fail_inner_certificate; return r)
            relative_ok=_relative_gap_ok(r.gap,r.upper,gap_rel)
            if r.gap<=gap_abs && relative_ok
                event[:certificate_accepted]=true
                _count!(ledger,:coordinate_retry_accepts)
                r.status=:certified; return r
            end
        end
        if bits>=128
            event=_begin_model_call!(ledger;event=:fallback,bits)
            fallback_start=time_ns()
            # A narrow evaluation of a poor incumbent needs a new generator, not just more digits.
            setprecision(BigFloat,bits) do
                original=_oracle_stage(()->source(bits),ledger,:direction,:model_data;precision=bits)
                precise=_oracle_stage(()->_convert_model(original,x->BigFloat(_mid(x))),
                    ledger,:direction,:model_assembly;precision=bits)
                vv,oo,ii=if m<=2
                    _oracle_stage(ledger,:direction,:breakpoint_solve;precision=bits) do
                        m==1 ? (_weighted_candidate(precise,[big(1)//big(1)];T=BigFloat),
                            [big(1)//big(1)],1) : _breakpoint_candidate(precise;T=BigFloat)
                    end
                else
                    _clarabel_candidate(precise,gap_abs,max(0.001,time_limit-(time_ns()-start)/1e9);ledger)
                end
                original=_oracle_stage(()->source(bits),ledger,:direction,:model_data;precision=bits)
                ll,ql,uu,dd=certify_direction(original,vv,oo;bits,ledger)
                event[:inner_iters]=ii
                r.inner_iters=r.inner_iters===nothing || ii===nothing ? nothing : r.inner_iters+ii
                if uu<r.upper
                    r.direction=vv; r.omega=oo; r.value_lower=ql; r.upper=uu; r.deltas=dd
                    r.backend=m<=2 ? :breakpoint_bigfloat : :clarabel_bigfloat
                end
                r.lower=max(r.lower,ll); r.gap=_gap(r.lower,r.upper)
            end
            r.elapsed=(time_ns()-start)/1e9
            merge!(event,Dict(:event=>:fallback,:precision=>bits,
                :elapsed=>(time_ns()-fallback_start)/1e9,
                :inner_iters=>event[:inner_iters],
                :lower=>r.lower,:upper=>r.upper,:gap=>r.gap,:status=>:candidate))
            push!(r.trace,event)
            _check_budget(ledger)
            r.elapsed<time_limit || (r.status=:fail_inner_certificate; return r)
            relative_ok=_relative_gap_ok(r.gap,r.upper,gap_rel)
            if r.gap<=gap_abs && relative_ok
                r.status=:certified; r.elapsed=(time_ns()-start)/1e9; return r
            end
        end
    end
    catch err
        err isa ModelBudgetError || rethrow()
        r.status=err.status; r.elapsed=(time_ns()-start)/1e9; return r
    end
    r.status=:fail_inner_certificate; r.elapsed=(time_ns()-start)/1e9; r
    finally
        _finalize_model_event!(event)
        @isdefined(r) && (r.elapsed=(time_ns()-start)/1e9)
        _end_deadline_model!(ledger,deadline_scope)
    end
end
function solve_model(prob::P2Problem,x::ProductPoint;beta=1.0,ledger=nothing,kwargs...)
    oracle=bits->interval_model_data(prob,x,beta,bits;ledger)
    prob.polytopes===nothing ? solve_model(nothing;oracle,ledger,kwargs...) :
        _solve_robust_model(;oracle,ledger,kwargs...)
end
