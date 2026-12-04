module SDFront

using LinearAlgebra, SparseArrays, SQLite, DBInterface, JSON, SHA, Statistics, Dates
import ProxGradCMOPHM as PG
include("NumericsResults.jl")
const NR=NumericsResults
const IA=PG.IA
const Clarabel=PG.Clarabel
const VERSION="1.0.3"
const GAP_ABS=1//10^7

exact_json(x::Real)=let q=PG._exact_rational(x)
    Dict("numerator"=>string(numerator(q)),"denominator"=>string(denominator(q)))
end
read_exact(x::Real)=PG._exact_rational(x)
read_exact(x::AbstractDict)=parse(BigInt,x["numerator"])//parse(BigInt,x["denominator"])
point(r)=BigFloat.(read_exact.(r["point"]))
gap(r)=BigFloat(read_exact(r["gap"]))
certified(r)=get(r,"status",nothing)=="certified" && 0<=read_exact(r["gap"])<=GAP_ABS

function validate_problem(p)
    p.name==:SD && length(p.lower)==4 && length(p.B)==2 &&
        p.weights==Matrix{Float64}(I,2,2) && all(0 .< p.lower .< p.upper) ||
        throw(ArgumentError("the reference solver requires the original two-objective SD positive box"))
    # f1=a'x; f2=sum(c_j/x_j), c_j>0. Both support functions are convex.
    true
end

function _objective_intervals(p,x,C)
    xx=C.(x)
    # Four-dimensional original-data support solves are inexpensive over Q.
    # This avoids a fixed Float64-preconditioner accuracy floor at large mu.
    [PG._eu_f(:SD,xx,i,C)+C(PG._exact_rational(p.delta)*
        sum(abs,transpose(Rational{BigInt}.(p.B[i]))\PG._exact_rational.(x))) for i=1:2]
end
function objective_bounds(p,x;bits=256)
    PG.interval_scope(bits) do C,T
        PG._bounds.(_objective_intervals(p,x,C))
    end
end

function _epsilon_bounds(p,epsilon,epsilon_point,bits)
    epsilon_point!==nothing && return objective_bounds(p,epsilon_point;bits)[2]
    epsilon===nothing && return nothing
    PG.interval_scope(bits) do C,T
        PG._bounds(C(epsilon))
    end
end

function _support_face(p,i,x)
    B=BigFloat.(p.B[i]);xx=BigFloat.(x)
    signs=sign.(transpose(B)\xx)
    PG._exact_rational.(B\(BigFloat(p.delta).*signs))
end

function _repair_witness(p,i,raw)
    q=PG._exact_rational.(raw)
    bound=maximum(abs,Rational{BigInt}.(p.B[i])*q)
    scale=iszero(bound) ? 1//1 : min(1//1,PG._exact_rational(p.delta)/bound)
    scale.*q
end

function _lagrangian_point(p,w,raw,mu)
    z=[BigFloat.(_repair_witness(p,i,raw[i])) for i=1:2]
    b=sqrt(big(2));linear=BigFloat[2,b,b,1];reciprocal=BigFloat[2,2b,2b,2]
    mass=BigFloat[w[1],w[2]+mu]
    a=mass[1].*(linear+z[1])+mass[2].*z[2];c=mass[2].*reciprocal
    [PG._exact_rational(clamp(a[j]>0 && c[j]>0 ? sqrt(c[j]/a[j]) :
        a[j]>0 ? BigFloat(p.lower[j]) : BigFloat(p.upper[j]),BigFloat(p.lower[j]),BigFloat(p.upper[j]))) for j=1:4]
end

"""Conic candidate only; no solver status or conic dual objective is a certificate."""
function _candidate(p,weights,epsilon_bounds,T,seconds)
    n=length(p.lower); nv=6n
    rows=Int[];cols=Int[];vals=T[];rhs=T[]
    function row!(entries,b)
        r=length(rhs)+1;push!(rhs,T(b))
        for (j,v) in entries
            iszero(v) && continue
            push!(rows,r);push!(cols,j);push!(vals,T(v))
        end
    end
    aidx(i,j)=n+(i-1)*2n+j
    bidx(i,j)=2n+(i-1)*2n+j
    for i=1:2,j=1:n
        row!(vcat([(k,-one(T)) for k in j:j],[(aidx(i,k),T(p.B[i][k,j])) for k=1:n]),0)
    end
    for i=1:2,j=1:n
        row!([(aidx(i,j),1),(bidx(i,j),-1)],0)
        row!([(aidx(i,j),-1),(bidx(i,j),-1)],0)
    end
    for j=1:n
        row!([(j,1)],p.upper[j]);row!([(j,-1)],-p.lower[j])
    end
    b=sqrt(T(2)); linear=T[2,b,b,1];reciprocal=T[2,2b,2b,2]
    tol=T==Float64 ? T(1e-12) : T(2)^(-min(precision(T)÷2,160))
    epsilon_row=0
    if epsilon_bounds!==nothing
        target=T(first(epsilon_bounds))
        # Solve strictly inside the original constraint, then verify original data.
        target-=10tol*max(one(T),abs(target))
        row!(vcat([(5n+j,reciprocal[j]) for j=1:n],[(bidx(2,j),T(p.delta)) for j=1:n]),target)
        epsilon_row=length(rhs)
    end
    nonnegative=length(rhs)-2n
    for j=1:n
        # (x+r,2,x-r) in SOC is equivalent to x*r>=1 on the positive box.
        row!([(j,-1),(5n+j,-1)],0)
        row!(Tuple{Int,T}[],2)
        row!([(j,-1),(5n+j,1)],0)
    end
    cost=zeros(T,nv);cost[1:n].=T(weights[1]).*linear
    cost[5n+1:6n].=T(weights[2]).*reciprocal
    for i=1:2,j=1:n;cost[bidx(i,j)]=T(weights[i])*T(p.delta);end
    settings=Clarabel.Settings{T}(verbose=false,max_iter=400,max_threads=1,time_limit=seconds,
        tol_gap_abs=tol,tol_gap_rel=tol,tol_feas=tol,reduced_tol_gap_abs=tol,
        reduced_tol_gap_rel=tol,reduced_tol_feas=tol)
    if T==BigFloat
        settings.static_regularization_constant=tol^2
        settings.static_regularization_proportional=eps(T)^2
        settings.dynamic_regularization_eps=tol^2
        settings.dynamic_regularization_delta=tol/100
        settings.iterative_refinement_reltol=tol/100
        settings.iterative_refinement_abstol=tol/100
    end
    solver=Clarabel.Solver{T}()
    cones=[Clarabel.ZeroConeT(2n),Clarabel.NonnegativeConeT(nonnegative),
        [Clarabel.SecondOrderConeT(3) for _=1:n]...]
    Clarabel.setup!(solver,spzeros(T,nv,nv),cost,sparse(rows,cols,vals,length(rhs),nv),rhs,cones,settings)
    sol=Clarabel.solve!(solver)
    all(isfinite,sol.x) && all(isfinite,sol.z) || error("nonfinite reference candidate")
    mu=epsilon_row==0 ? zero(T) : max(zero(T),sol.z[epsilon_row])
    mass=T[weights[1],weights[2]+mu]
    witness=[iszero(mass[i]) ? zeros(T,n) : -sol.z[(i-1)*n+1:i*n]./mass[i] for i=1:2]
    xx=clamp.(PG._exact_rational.(sol.x[1:n]),PG._exact_rational.(p.lower),PG._exact_rational.(p.upper))
    (;point=xx,mu=PG._exact_rational(mu),raw_witness=[PG._exact_rational.(v) for v in witness],
        native_status=string(sol.status),iterations=Int(sol.iterations))
end

"""Original-data lower bound: minimize a separable support Lagrangian over the box."""
function _certify(p,candidate,weights,epsilon,epsilon_point,bits)
    PG.interval_scope(bits) do C,T
        xx=candidate.point
        all(PG._exact_rational.(p.lower).<=xx.<=PG._exact_rational.(p.upper)) ||
            throw(ArgumentError("reference point outside original box"))
        e=_epsilon_bounds(p,epsilon,epsilon_point,bits)
        objectives=_objective_intervals(p,xx,C)
        feasible=e===nothing || (epsilon_point!==nothing && xx==PG._exact_rational.(epsilon_point)) ||
            IA.sup(objectives[2])<=first(e)
        feasible || return nothing
        mu=candidate.mu
        mu>=0 || throw(ArgumentError("negative epsilon multiplier"))
        raw=candidate.raw_witness
        z=[C.(_repair_witness(p,i,raw[i])) for i=1:2]
        mass=[C(weights[1]),C(weights[2])+C(mu)]
        b=sqrt(C(2));a=[C(2),b,b,C(1)];c=[C(2),2b,2b,C(2)]
        lower=e===nothing ? C(0) : -C(mu)*C(last(e))
        for j=1:4
            aj=mass[1]*(a[j]+z[1][j])+mass[2]*z[2][j]
            bj=mass[2]*c[j]
            # Replacing coefficients by their downward endpoints underestimates
            # a*x+b/x for all x>0, including uncertain signs of a.
            aa=C(IA.inf(aj));bb=C(max(BigFloat(0),IA.inf(bj)))
            l,u=C(p.lower[j]),C(p.upper[j])
            t=if IA.inf(aa)>0 && IA.inf(bb)>0
                PG._interval_min((u,PG._interval_max((l,sqrt(bb/aa)))))
            elseif IA.sup(aa)<=0
                u
            elseif IA.sup(bb)==0
                l
            else
                # aa is a point interval; this branch is a safe fallback only.
                IA.interval(BigFloat,BigFloat(p.lower[j]),BigFloat(p.upper[j]))
            end
            lower+=aa*t+bb/t
        end
        value=C(weights[1])*objectives[1]+C(weights[2])*objectives[2]
        L=first(PG._bounds(lower));U=last(PG._bounds(value))
        L<=U || throw(DomainError((L,U),"inconsistent reference certificate"))
        g=last(PG._bounds(C(U)-C(L)))
        Dict{String,Any}("status"=>"certified","point"=>exact_json.(xx),
            "weights"=>exact_json.(collect(weights)),"epsilon"=>epsilon===nothing ? nothing : exact_json(epsilon),
            "epsilon_point"=>epsilon_point===nothing ? nothing : exact_json.(epsilon_point),
            "dual_mu"=>exact_json(mu),"raw_witness"=>[exact_json.(v) for v in raw],
            "precision_bits"=>bits,"lower"=>exact_json(L),"upper"=>exact_json(U),"gap"=>exact_json(g),
            "objective_bounds"=>[[exact_json(lo),exact_json(hi)] for (lo,hi) in PG._bounds.(objectives)],
            "native_status"=>candidate.native_status,"iterations"=>candidate.iterations)
    end
end

function _restore_epsilon_candidate(p,candidate,epsilon,epsilon_point,anchor,bits,deadline)
    e=_epsilon_bounds(p,epsilon,epsilon_point,bits)
    feasible(x)=(epsilon_point!==nothing && x==epsilon_point) ||
        last(objective_bounds(p,x;bits)[2])<=first(e)
    xx=candidate.point
    feasible(xx) && return candidate
    if anchor===nothing || !feasible(anchor)
        if epsilon_point!==nothing
            # Its original F2 value defines this request, so the source point
            # is feasible even when interval endpoints overlap at equality.
            anchor=epsilon_point
        elseif anchor===nothing
            return candidate
        else
            throw(ArgumentError("epsilon feasibility anchor does not satisfy the original constraint"))
        end
    end
    # The box and F2 sublevel are convex. Restore the native primal along the
    # segment to a separately verified feasible point, without changing epsilon.
    # The independent primal/dual gap must still accept the restored point.
    low=0//big(1);high=1//big(1);restored=anchor
    for _=1:64
        time()<deadline || break
        mid=(low+high)/2
        trial=(1-mid).*xx.+mid.*anchor
        if feasible(trial)
            high=mid;restored=trial
        else
            low=mid
        end
    end
    merge(candidate,(;point=restored))
end

function solve_sd(p;weights=(1,0),epsilon=nothing,epsilon_point=nothing,feasible_point=nothing,
        gap_abs=1e-7,time_limit=30.,candidate_fn=_candidate)
    validate_problem(p)
    w=Tuple(PG._exact_rational.(collect(weights)))
    length(w)==2 && all(>=(0),w) && sum(w)>0 || throw(ArgumentError("invalid objective weights"))
    epsilon===nothing || epsilon_point===nothing || throw(ArgumentError("use one epsilon representation"))
    (epsilon===nothing && epsilon_point===nothing) || w==(1,0) ||
        throw(ArgumentError("epsilon solves minimize the first objective"))
    0<gap_abs<=Float64(GAP_ABS) && time_limit>0 || throw(ArgumentError("invalid certificate budget"))
    epsilon=epsilon===nothing ? nothing : PG._exact_rational(epsilon)
    epsilon_point=epsilon_point===nothing ? nothing : PG._exact_rational.(epsilon_point)
    feasible_point=feasible_point===nothing ? nothing : PG._exact_rational.(feasible_point)
    if feasible_point!==nothing
        (epsilon!==nothing || epsilon_point!==nothing) && length(feasible_point)==4 &&
            all(PG._exact_rational.(p.lower).<=feasible_point.<=PG._exact_rational.(p.upper)) ||
            throw(ArgumentError("epsilon feasibility anchor must be in the original box"))
    end
    requested_goal=PG._exact_rational(gap_abs)
    goal=w==(0,1) && epsilon===nothing && epsilon_point===nothing ?
        min(requested_goal,1//big(10)^18) : requested_goal
    deadline=time()+time_limit;details=String[];best=nothing
    for (attempt,bits) in enumerate((128,128,256,512,1024))
        time()<deadline || break
        try
            r=setprecision(BigFloat,bits) do
                e=_epsilon_bounds(p,epsilon,epsilon_point,bits)
                if e!==nothing
                    floor=first(objective_bounds(p,p.upper;bits)[2])-
                        last(PG.interval_scope((C,T)->PG._bounds(PG._eu_support_enclosure(p,p.upper,2,C)),bits))
                    last(e)<floor && throw(ArgumentError("epsilon is below the positive reciprocal lower bound"))
                end
                candidate=candidate_fn(p,w,e,attempt==1 ? Float64 : BigFloat,max(.001,deadline-time()))
                if epsilon_point!==nothing || (epsilon!==nothing && feasible_point!==nothing)
                    candidate=_restore_epsilon_candidate(p,candidate,epsilon,epsilon_point,feasible_point,bits,deadline)
                end
                cert=_certify(p,candidate,w,epsilon,epsilon_point,bits)
                if cert===nothing && epsilon_point!==nothing
                    candidate=merge(candidate,(;point=epsilon_point))
                    cert=_certify(p,candidate,w,epsilon,epsilon_point,bits)
                end
                if epsilon_point!==nothing && attempt>1 && cert!==nothing &&
                        read_exact(cert["gap"])>goal
                    # Near the minimum of F2, Slater margins collapse and the
                    # conic candidate may stop with an undersized multiplier.
                    # Every nonnegative multiplier with these repaired support
                    # witnesses is still dual-feasible for the ORIGINAL model.
                    # Search larger multipliers; do not alter epsilon or xbar.
                    for raw in (candidate.raw_witness,[_support_face(p,i,epsilon_point) for i=1:2])
                        low=0//1
                        for shift in 0:2:128
                            time()<deadline || break
                            mu=max(candidate.mu,1//1)*(big(2)^shift)
                            stronger=merge(candidate,(;point=_lagrangian_point(p,w,raw,mu),mu,raw_witness=raw))
                            trial=_certify(p,stronger,w,epsilon,epsilon_point,bits)
                            if trial===nothing
                                low=mu;continue
                            end
                            read_exact(trial["gap"])<read_exact(cert["gap"]) && (cert=trial)
                            high=mu
                            for _=1:80
                                read_exact(cert["gap"])<=goal && break
                                time()<deadline || break
                                mid=(low+high)/2
                                probe=merge(stronger,(;mu=mid,point=_lagrangian_point(p,w,raw,mid)))
                                ev=_certify(p,probe,w,epsilon,epsilon_point,bits)
                                if ev===nothing
                                    low=mid
                                else
                                    high=mid
                                    read_exact(ev["gap"])<read_exact(cert["gap"]) && (cert=ev)
                                end
                            end
                            break
                        end
                        read_exact(cert["gap"])<=goal && break
                    end
                end
                cert
            end
            if r!==nothing && (best===nothing || read_exact(r["gap"])<read_exact(best["gap"]))
                best=r
            end
            if r!==nothing && read_exact(r["gap"])<=goal
                r["preferred_gap"]=exact_json(goal);r["preferred_gap_met"]=true
                return r
            end
            push!(details,"$bits bits: "*(r===nothing ? "candidate not independently feasible" :
                "$(r["native_status"]), gap $(gap(r)), mu $(Float64(read_exact(r["dual_mu"])))"))
        catch err
            err isa InterruptException && rethrow()
            err isa ArgumentError && occursin("epsilon is below",sprint(showerror,err)) && rethrow()
            push!(details,"$bits bits: "*sprint(showerror,err))
        end
    end
    # Extra endpoint accuracy improves the range enclosure but is not a new
    # acceptance requirement. Retain the best ORIGINAL-data certificate even
    # when later refinements stall or fail. The range uses its actual gap.
    if best!==nothing && read_exact(best["gap"])<=requested_goal
        best["preferred_gap"]=exact_json(goal)
        best["preferred_gap_met"]=read_exact(best["gap"])<=goal
        return best
    end
    error("SD reference certificate unresolved within budget: "*join(details,"; "))
end

"""Enclose the F1 range of the exact front, including endpoint location error."""
function front_range_bounds(p,firstcert,lastcert)
    verify_certificate(p,firstcert) && verify_certificate(p,lastcert) ||
        throw(ArgumentError("front endpoints need original-data certificates"))
    read_exact.(firstcert["weights"])==[1,0] && read_exact.(lastcert["weights"])==[0,1] ||
        throw(ArgumentError("front endpoint objectives differ"))
    all(r->r["epsilon"]===nothing && r["epsilon_point"]===nothing,(firstcert,lastcert)) ||
        throw(ArgumentError("front endpoints must be unconstrained objective minima"))
    PG.interval_scope(256) do C,T
        c=[C(2),C(2)*sqrt(C(2)),C(2)*sqrt(C(2)),C(2)]
        strong=minimum(IA.inf(C(2)*c[j]/C(p.upper[j])^3) for j=1:4)
        # ||grad f1||=3; sup_{z in Z1}||z|| <= 2delta||B1^-1||inf.
        lip=C(3)+C(2)*C(p.delta)*C(p.inverse_norm[1])
        radius=sqrt(C(2)*C(read_exact(lastcert["gap"]))/C(strong))
        f=lastcert["objective_bounds"][1]
        range=IA.interval(BigFloat,IA.inf(C(read_exact(f[1]))),IA.sup(C(read_exact(f[2]))))-
            IA.interval(BigFloat,IA.inf(C(read_exact(firstcert["lower"]))),IA.sup(C(read_exact(firstcert["upper"]))))+
            IA.interval(BigFloat,-IA.sup(lip*radius),IA.sup(lip*radius))
        lo,hi=PG._bounds(range)
        lo>0 || throw(ArgumentError("front objective range is not positively certified"))
        PG._exact_rational(lo),PG._exact_rational(hi)
    end
end

function verify_certificate(p,r)
    try
        validate_problem(p)
        certified(r) || return false
        bits=Int(r["precision_bits"])
        candidate=(;point=read_exact.(r["point"]),mu=read_exact(r["dual_mu"]),
            raw_witness=[read_exact.(v) for v in r["raw_witness"]],
            native_status=r["native_status"],iterations=Int(r["iterations"]))
        epsilon=r["epsilon"]===nothing ? nothing : read_exact(r["epsilon"])
        ep=r["epsilon_point"]===nothing ? nothing : read_exact.(r["epsilon_point"])
        w=Tuple(read_exact.(r["weights"]))
        length(w)==2 && all(>=(0),w) && sum(w)>0 || return false
        epsilon===nothing || ep===nothing || return false
        constrained=epsilon!==nothing || ep!==nothing
        if constrained
            w==(1,0) || return false
        else
            iszero(candidate.mu) || return false
        end
        fresh=_certify(p,candidate,w,epsilon,ep,bits)
        fresh!==nothing && certified(fresh) && read_exact(r["lower"])<=read_exact(fresh["lower"]) &&
            read_exact(fresh["upper"])<=read_exact(r["upper"]) &&
            read_exact(r["gap"])>=read_exact(r["upper"])-read_exact(r["lower"]) &&
            length(r["objective_bounds"])==2 && all(i->
                read_exact(r["objective_bounds"][i][1])<=read_exact(fresh["objective_bounds"][i][1]) &&
                read_exact(fresh["objective_bounds"][i][2])<=read_exact(r["objective_bounds"][i][2]),1:2)
    catch err
        err isa InterruptException && rethrow()
        false
    end
end

isfile(joinpath(@__DIR__,"sd_front_workflow.jl")) && include("sd_front_workflow.jl")
end
