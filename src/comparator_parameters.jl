"""Smallest Float64 not below a finite nonnegative certified bound."""
function _parameter_float_up(bound)
    isfinite(bound) && bound>=0 || throw(ArgumentError("nonfinite parameter bound"))
    value=Float64(bound)
    isfinite(value) || throw(ArgumentError("parameter bound exceeds Float64 range"))
    _exact_rational(value)<_exact_rational(bound) && (value=nextfloat(value))
    isfinite(value) || throw(ArgumentError("parameter rounding overflow"))
    value
end

"""Fixed per-start parameter for the full-step predecessor.

The Cauchy prescription is global for c<=3. Squared-distance blocks use a
certified enclosing level/step region; this is a parameter prescription,
not a global smoothness claim. Singular power inputs are unavailable.
"""
function liu_parameter(prob::P2Problem,x::ProductPoint;ledger=nothing)
    prob.power!==nothing && return (l=nothing,L=Inf,kind=:unavailable,
        inputs=Dict{String,Any}("reason"=>"no finite bound at the prescribed power singularity"))
    all(isfinite,prob.kappa) && all(>=(0),prob.kappa) &&
        all(isfinite,prob.rho) && all(>=(0),prob.rho) ||
        throw(ArgumentError("the parameter prescription requires nonnegative finite coefficients"))
    _check_budget(ledger)
    result=interval_scope(256) do C,T
        inputs=Dict{String,Any}("rounding"=>"interval upper endpoints; upward Float64 l",
            "rho"=>copy(prob.rho),"kappa"=>[collect(prob.kappa[:,i]) for i in 1:prob.m])
        components=BigFloat[]
        kind=if prob.loss==:cauchy
            0<prob.cauchy_c<=3 || throw(ArgumentError("global Cauchy bound requires 0<c<=3"))
            inputs["cauchy_c"]=prob.cauchy_c
            for i in 1:prob.m
                push!(components,max(BigFloat(prob.rho[i]),
                    _upper(C(2)*sum(C.(prob.kappa[:,i])))))
            end
            :global_cauchy
        elseif prob.loss==:squared
            all(>(0),prob.kappa) ||
                throw(ArgumentError("regional anchor radius requires positive weights"))
            values=interval_values(prob,x,256;ledger,include_g=true,phase=:base)
            energy=max(BigFloat(0),_upper(sum(values)))
            isfinite(energy) || throw(ArgumentError("nonfinite initial level energy"))
            origin=fill(C(0),prob.d)
            radii=[hyperbolic_distance(origin,C.(prob.anchors[i][:,j]))
                for j in axes(prob.kappa,1),i in 1:prob.m]
            radius=minimum(_upper(radii[j,i]+sqrt(C(2)*C(energy)/C(prob.kappa[j,i])))
                for j in axes(prob.kappa,1),i in 1:prob.m)
            gradient=maximum(_upper(sum(C(prob.kappa[j,i])*(C(radius)+radii[j,i])
                for j in axes(prob.kappa,1))) for i in 1:prob.m)
            segment=_upper(C(radius)+C(gradient)+C(1))
            inputs["energy_upper"]=energy
            inputs["anchor_radii"]=[[_upper(radii[j,i]) for j in axes(prob.kappa,1)]
                for i in 1:prob.m]
            inputs["base_radius"]=radius
            inputs["gradient_bound"]=gradient
            inputs["candidate_padding"]=1
            inputs["segment_radius"]=segment
            for i in 1:prob.m
                bound=sum(C(prob.kappa[j,i])*let distance=C(segment)+radii[j,i]
                    _upper(distance)==0 ? C(1) : distance/tanh(distance)
                end for j in axes(prob.kappa,1))
                push!(components,max(BigFloat(prob.rho[i]),_upper(bound)))
            end
            :regional
        else
            throw(ArgumentError("unsupported smooth loss for the predecessor parameter"))
        end
        bound=maximum(components)
        target=_upper(C(101//100)*C(max(BigFloat(1),bound)))
        value=_parameter_float_up(target)
        value>bound || throw(ArgumentError("parameter does not strictly exceed the bound"))
        inputs["component_bounds"]=components
        inputs["bound_kind"]=string(kind)
        (l=value,L=bound,kind=kind,inputs=inputs)
    end
    _check_budget(ledger)
    result
end
