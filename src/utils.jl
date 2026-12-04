# ============================================================================
# Utilities: derivative checking, elapsed-time formatting
# ============================================================================

"""
    check_derivatives(F, JF, x; ind=nothing, eps1=1e-5, eps2=1e-5)

Check analytical gradients against central finite differences.

# Arguments
- `F`: objective function F: Rⁿ → Rᵐ (returns vector)
- `JF`: Jacobian function JF: Rⁿ → Rᵐˣⁿ
- `x`: point at which to check
- `ind`: objective index to check (nothing = check all)
- `eps1`, `eps2`: step sizes for finite differences

# Returns
- `max_error`: maximum absolute error across all checked components
- `errors`: dictionary mapping (objective_index, variable_index) → error
"""
function check_derivatives(F::Function, JF::Function, x::AbstractVector;
                           ind::Union{Nothing,Int}=nothing,
                           eps1::Float64=1e-5, eps2::Float64=1e-5)
    n = length(x)
    J_analytic = JF(x)
    m = size(J_analytic, 1)

    indices = ind === nothing ? (1:m) : [ind]
    max_error = 0.0
    errors = Dict{Tuple{Int,Int}, Float64}()

    x_work = copy(x)

    for i in indices
        for j in 1:n
            tmp = x_work[j]

            # First step size
            step1 = eps1 * max(abs(tmp), 1.0)
            x_work[j] = tmp + step1
            fp1 = F(x_work)[i]
            x_work[j] = tmp - step1
            fm1 = F(x_work)[i]
            gdiff1 = (fp1 - fm1) / (2.0 * step1)

            # Second step size
            step2 = eps2 * max(abs(tmp), 1e-3)
            x_work[j] = tmp + step2
            fp2 = F(x_work)[i]
            x_work[j] = tmp - step2
            fm2 = F(x_work)[i]
            gdiff2 = (fp2 - fm2) / (2.0 * step2)

            x_work[j] = tmp

            err = min(abs(J_analytic[i,j] - gdiff1), abs(J_analytic[i,j] - gdiff2))
            errors[(i, j)] = err
            max_error = max(max_error, err)
        end
    end

    return max_error, errors
end

"""
    format_elapsed(seconds) -> String

Format elapsed time as human-readable string (e.g., "42s", "3.2m", "1.5h").
"""
function format_elapsed(elapsed)
    if elapsed < 60
        return @sprintf("%.0fs", elapsed)
    elseif elapsed < 3600
        return @sprintf("%.1fm", elapsed / 60)
    else
        return @sprintf("%.1fh", elapsed / 3600)
    end
end
