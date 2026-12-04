"""Check SQP-GS candidates in the original, unscaled QP data.

The four existing residual tolerances remain unchanged. The additional gap
and feasible-zero checks prevent a small scaled KKT residual from accepting
an objective error large enough to manufacture a null step.
"""
function _sqpgs_qp_residuals(H,cost,A,rhs,n,primal,dual;feasible_primal=nothing)
    finite=all(isfinite,primal) && all(isfinite,dual)
    if !finite
        return (;accepted=false,primal_residual=Inf,dual_residual=Inf,
            dual_sign_residual=Inf,complementarity_residual=Inf,
            duality_gap_residual=Inf,zero_step_objective_excess=Inf,
            primal_objective=Inf,dual_objective=-Inf)
    end
    Ax=A*primal
    Px=vcat(H*primal[1:n],zeros(length(primal)-n))
    Atz=A'*dual
    primal_residual=maximum(max.(Ax-rhs,0)./(1 .+abs.(rhs));init=0.0)
    dual_residual=norm(Px+cost+Atz,Inf)/
        (1+max(norm(Px,Inf),norm(cost,Inf),norm(Atz,Inf)))
    dual_sign_residual=maximum(max.(-dual,0);init=0.0)
    complementarity_residual=maximum(abs.(dual.*(Ax-rhs))./
        (1 .+abs.(dual).*max.(abs.(Ax),abs.(rhs)));init=0.0)
    # Higher precision here evaluates the represented QP data; it neither
    # changes the QP nor certifies convexity of a roundoff-indefinite Hessian.
    primal_objective,dual_objective,duality_gap_residual,zero_step_objective_excess=
        setprecision(BigFloat,128) do
            x=BigFloat.(primal); z=BigFloat.(dual); c=BigFloat.(cost)
            halfquad=dot(x[1:n],BigFloat.(H)*x[1:n])/2
            obj=halfquad+dot(c,x)
            dobj=-halfquad-dot(BigFloat.(rhs),z)
            zeroobj=if feasible_primal===nothing
                zero(BigFloat)
            else
                dot(c,BigFloat.(feasible_primal))+
                    dot(BigFloat.(feasible_primal[1:n]),
                        BigFloat.(H)*BigFloat.(feasible_primal[1:n]))/2
            end
            # Use the reduction's units: a large constant epigraph offset
            # must not make a spurious negative predicted reduction pass.
            gap=abs(obj-dobj)/(1+max(abs(obj-zeroobj),abs(dobj-zeroobj)))
            excess=feasible_primal===nothing ? zero(BigFloat) :
                max(zero(BigFloat),obj-zeroobj)
            Float64.((obj,dobj,gap,excess))
        end
    accepted=max(primal_residual,dual_residual,dual_sign_residual,
        complementarity_residual)<=SQPGS_DEFAULTS.qp_check_tol &&
        max(duality_gap_residual,zero_step_objective_excess)<=
            SQPGS_DEFAULTS.qp_feasibility_tol
    (;accepted,primal_residual,dual_residual,dual_sign_residual,
        complementarity_residual,duality_gap_residual,zero_step_objective_excess,
        primal_objective,dual_objective)
end

"""Invertible coordinates and positive row scaling for the same QP.

The spectral floor bounds the coordinate transform, not H: even a tiny
negative original eigenvalue is retained in the congruence-transformed H.
"""
function _sqpgs_qp_transform(H,cost,A,rhs,n,feasible_primal)
    # Coordinates may use a Float64 spectral estimate; the transformed and
    # checked QPs retain the original high-precision H without any eigenvalue edit.
    eig=eigen(Symmetric(Float64.(H)))
    spectral_scale=max(maximum(abs,eig.values),floatmin(Float64))
    floor=sqrt(eps(Float64))*spectral_scale
    C=eig.vectors*Diagonal(inv.(sqrt.(max.(abs.(eig.values),floor))))
    variables=Matrix{Float64}(I,length(cost),length(cost))
    variables[1:n,1:n]=C
    shifted=rhs-A*feasible_primal
    transformed=A*variables
    rows=[inv(max(1.0,abs(shifted[i]),maximum(abs,view(transformed,i,:))))
        for i in eachindex(rhs)]
    (;H=Matrix(Symmetric(C'*H*C)),cost=variables'*cost,
        A=sparse(rows.*transformed),rhs=rows.*shifted,variables,rows)
end

function _sqpgs_qp_native(w,H,cost,A,rhs,n,::Type{T};shift=nothing) where {T}
    _sqpgs_checkpoint(w)
    nv=length(cost); nr=length(rhs)
    P=spzeros(T,nv,nv); P[1:n,1:n]=triu(T.(H))
    tol=T==Float64 ? T(SQPGS_DEFAULTS.qp_feasibility_tol) : T("1e-24")
    settings=Clarabel.Settings{T}(verbose=false,max_threads=1,
        max_iter=SQPGS_DEFAULTS.qp_maxiter,time_limit=_sqpgs_remaining(w),
        tol_feas=tol,tol_gap_abs=tol,tol_gap_rel=tol,
        reduced_tol_feas=tol,reduced_tol_gap_abs=tol,reduced_tol_gap_rel=tol)
    if T==BigFloat
        # These are linear-system pivot protections, not additions to H.
        # Their precision follows the already established BigFloat adapters.
        tiny=max(eps(T)^2,tol^2)
        settings.static_regularization_constant=tiny
        settings.static_regularization_proportional=eps(T)^2
        settings.dynamic_regularization_eps=tiny
        settings.dynamic_regularization_delta=tol/100
        settings.iterative_refinement_reltol=tol/100
        settings.iterative_refinement_abstol=tol/100
    end
    solver=Clarabel.Solver{T}()
    rhsT=T.(rhs)
    shift===nothing || (rhsT-=T.(A)*T.(shift))
    Clarabel.setup!(solver,P,T.(cost),sparse(T.(A)),rhsT,
        [Clarabel.NonnegativeConeT(nr)],settings)
    _sqpgs_checkpoint(w)
    solver.settings.time_limit=_sqpgs_remaining(w)
    w.qp_solves+=1
    sol=Clarabel.solve!(solver)
    _sqpgs_checkpoint(w)
    sol.status==Clarabel.MAX_TIME && throw(_SQPGSTimeLimit())
    primal=sol.x
    shift===nothing || (primal=primal+T.(shift))
    # Keep the solver's arithmetic through the checks and SQP step. Rounding a
    # valid BigFloat solution here can destroy stationarity by cancellation.
    (;primal=copy(primal),dual=copy(sol.z),
        status=sol.status,iterations=Int(sol.iterations))
end

"""Return a checked candidate for the unchanged SQP-GS primal QP.

Float64 keeps the ordinary one-solve path. Only rejected native candidates
are retried in equivalent scaled coordinates and then at 256 bits, sharing
the original deadline and work counter.
No Hessian shift, history reset or SQP-GS parameter change is made.
"""
function _sqpgs_qp_candidate(w,H,cost,A,rhs,n;feasible_primal=nothing)
    size(H)==(n,n) && size(A)==(length(rhs),length(cost)) ||
        throw(DimensionMismatch("SQP-GS QP data"))
    feasible_primal===nothing || (length(feasible_primal)==length(cost) &&
        all(iszero,view(feasible_primal,1:n))) ||
        throw(ArgumentError("SQP-GS feasible reference must have zero primary step"))
    native=Dict{Symbol,Any}(:backend=>:clarabel,:attempts=>Any[])
    w.diagnostics[:last_qp]=native
    for mode in (:native,:scaled,:bigfloat)
        _sqpgs_checkpoint(w)
        mode==:scaled && feasible_primal===nothing && continue
        T=mode==:bigfloat ? BigFloat : Float64
        attempt=Dict{Symbol,Any}(:precision_bits=>T==Float64 ? 53 : 256)
        attempt[:coordinates]=mode
        push!(native[:attempts],attempt)
        raw=try
            if T==BigFloat
                setprecision(BigFloat,256) do
                    _sqpgs_qp_native(w,H,cost,A,rhs,n,T;shift=feasible_primal)
                end
            elseif mode==:scaled
                t=_sqpgs_qp_transform(H,cost,A,rhs,n,feasible_primal)
                transformed=_sqpgs_qp_native(w,t.H,t.cost,t.A,t.rhs,n,T)
                merge(transformed,(;primal=feasible_primal+t.variables*transformed.primal,
                    dual=t.rows.*transformed.dual))
            else
                _sqpgs_qp_native(w,H,cost,A,rhs,n,T)
            end
        catch err
            err isa Union{InterruptException,_SQPGSTimeLimit} && rethrow()
            attempt[:error]=sprint(showerror,err)
            continue
        end
        attempt[:status]=string(raw.status)
        attempt[:qp_iteration_count]=raw.iterations
        checks=_sqpgs_qp_residuals(H,cost,A,rhs,n,raw.primal,raw.dual;
            feasible_primal)
        for (key,value) in pairs(checks); attempt[key]=value; end
        merge!(native,attempt)
        native[:fallback_count]=length(native[:attempts])-1
        if raw.status==Clarabel.SOLVED && checks.accepted
            _sqpgs_checkpoint(w)
            return (;primal=raw.primal,dual=raw.dual,diagnostics=copy(native))
        end
    end
    ev=eigvals(Symmetric(Float64.(H)))
    native[:hessian_min_eigenvalue]=first(ev)
    native[:hessian_max_eigenvalue]=last(ev)
    throw(_SQPGSFailure("Clarabel QP failed original-data primal/dual/objective checks"))
end

"""Compile each QP candidate path on a separate tiny synthetic problem.

Call this from an experiment's structural warm-up, outside measured/model
budgets. Its three native solves never enter an actual run's work counters.
"""
function _sqpgs_qp_warmup!()
    w=_SQPGSWork(nothing,nothing,time,nothing,time()+120.0,
        0,0,0,0,0,0,0,Dict{Symbol,Any}())
    H=reshape([1.0],1,1); cost=[0.0,1.0]
    A=sparse(reshape([1.0,-1.0],1,2)); rhs=[0.0]; v0=zeros(2)
    first=_sqpgs_qp_candidate(w,H,cost,A,rhs,1;feasible_primal=v0)
    t=_sqpgs_qp_transform(H,cost,A,rhs,1,v0)
    second=_sqpgs_qp_native(w,t.H,t.cost,t.A,t.rhs,1,Float64)
    third=setprecision(BigFloat,256) do
        _sqpgs_qp_native(w,H,cost,A,rhs,1,BigFloat;shift=v0)
    end
    for q in (first,second,third)
        _sqpgs_qp_residuals(H,cost,A,rhs,1,q.primal,q.dual;
            feasible_primal=v0).accepted ||
            throw(_SQPGSFailure("SQP-GS QP compilation fixture failed"))
    end
    big_direction=Ref(false);accepted_big_point=Ref(false)
    function observe(event)
        event.event==:qp && (big_direction[]|=eltype(event.d)==BigFloat)
        event.event==:iterate && (accepted_big_point[]|=
            event.alpha>0 && eltype(event.x)==BigFloat)
    end
    # This constant offset forces the checked fallback without altering any
    # production tolerance. Its unbounded affine objective is a warm-up only.
    fixture(x)=(1e12+only(x),[1.0],Float64[],zeros(0,1))
    core=sqpgs_solve(fixture,[0.0];pI=Int[],iter_max=5,seconds=120.,observer=observe)
    big_direction[] && accepted_big_point[] ||
        throw(_SQPGSFailure("SQP-GS warm-up missed BigFloat step consumption"))
    (;qp_solves=w.qp_solves,modes=(:native,:scaled,:bigfloat),
        core_bigfloat_consumed=true,core_qp_solves=core.qp_solves)
end
