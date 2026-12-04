"""Last accepted step rule; no model or objective evaluation is performed."""
_last_step_beta(beta,alpha,gamma,lower,upper)=
    clamp(alpha==1 ? beta/gamma : alpha*beta,lower,upper)

_lorentz_dot(a,b)=_dot(view(a,1:length(a)-1),view(b,1:length(b)-1))-a[end]*b[end]

"""BB1 parameter from past smooth gradients and the accepted model weights.

The previous gradient enclosure is already available from control statistics.
Its midpoint is used only for parameter selection, never certification.
"""
function _spectral_beta(config,current_beta,prob,x,next,omega,old_data,ledger)
    length(omega)==prob.m && all(>=(0),omega) && sum(omega)==1 ||
        throw(ArgumentError("spectral weights are not a feasible simplex vector"))
    _check_budget(ledger)
    setprecision(BigFloat,256) do
        weights=BigFloat.(omega)
        Gnew,hnew=smooth_gradients(prob,next;ledger)
        _count!(ledger,:beta_grad_evals,prob.m)
        _check_budget(ledger)
        G0=[sum(weights[i]*BigFloat(_mid(old_data.G[j,i])) for i in 1:prob.m) for j in 1:prob.d]
        h0=[sum(weights[i]*BigFloat(_mid(old_data.h[j,i])) for i in 1:prob.m) for j in 1:prob.q]
        G1=[sum(weights[i]*Gnew[j,i] for i in 1:prob.m) for j in 1:prob.d]
        h1=[sum(weights[i]*hnew[j,i] for i in 1:prob.m) for j in 1:prob.q]
        a=BigFloat.(x.s); b=BigFloat.(next.s)
        old_gradient=hyperbolic_frame(a)*G0
        transported=hyperbolic_transport(a,b,old_gradient)
        _count!(ledger,:parallel_transport_calls)
        yH=hyperbolic_frame(b)*G1-transported
        sH=-hyperbolic_log(b,a)
        _count!(ledger,:log_calls)
        dz=BigFloat.(next.z)-BigFloat.(x.z)
        ss=_lorentz_dot(sH,sH)+_sq(dz)
        sy=_lorentz_dot(sH,yH)+_dot(dz,h1-h0)
        _check_budget(ledger)
        _spectral_choice(config,current_beta,ss,sy)
    end
end

"""Select the next scale without discarding the scale of the accepted step."""
function _spectral_choice(config,current_beta,ss,sy)
    info=Dict{Symbol,Any}(:spectral_ss=>ss,:spectral_sy=>sy,:beta_clipped=>false)
    if !isfinite(ss) || !isfinite(sy)
        info[:beta_reason]=:nonfinite_curvature
        return current_beta,info
    end
    setprecision(BigFloat,256) do
        if sy<=0 || ss<=0
            raw=BigFloat(current_beta)/BigFloat(config.gamma)
            info[:beta_reason]=:nonpositive_curvature
        else
            raw=ss/sy
            info[:beta_reason]=:spectral
        end
        chosen=clamp(raw,BigFloat(config.beta_min),BigFloat(config.beta_max))
        info[:beta_clipped]=chosen!=raw
        # Prefer Float64 for ordinary settings, but its rounding must never
        # escape an exact/BigFloat bound or turn an accepted bound into 0/Inf.
        clamp(Float64(chosen),config.beta_min,config.beta_max),info
    end
end

"""Compact exact flat-coordinate statistics; these never evaluate g."""
function _adaptive_flat_trace(x,next,v)
    zeros=0; delayed=0
    for j in eachindex(x.z)
        endpoint=_exact_rational(x.z[j])+_exact_rational(v.w[j])
        if iszero(endpoint)
            zeros+=1
            !iszero(next.z[j]) && (delayed+=1)
        end
    end
    Dict{Symbol,Any}(:flat_z1=>x.z[1],
        :flat_endpoint_z1=>_exact_rational(x.z[1])+_exact_rational(v.w[1]),
        :flat_next_z1=>next.z[1],:flat_zero_endpoint_count=>zeros,
        :flat_zero_endpoint_nonzero_next_count=>delayed)
end
