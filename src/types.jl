"""One base or terminal iteration record with the per-component certificate ledger."""
struct IterRecord
    k::Int
    f_evals::Int
    elapsed::Float64
    values::Dict{Symbol,Any}
end
IterRecord(k::Int, f::Int, t::Real) = IterRecord(k, f, Float64(t), Dict{Symbol,Any}())

"""Common solver result; parametric points retain their canonical representation and precision."""
struct SolverResult{P}
    converged::Bool
    iterations::Int
    f_evals::Int
    cpu_time::Float64
    x::P
    flag::Symbol
    history::Vector{IterRecord}
    metrics::Dict{Symbol,Any}
end

function make_result(; converged::Bool, iterations::Int, f_evals::Int,
        cpu_time::Real, x, flag::Symbol, history=IterRecord[],
        metrics=Dict{Symbol,Any}())
    SolverResult(converged, iterations, f_evals, Float64(cpu_time), x, flag,
                 history, Dict{Symbol,Any}(metrics))
end
