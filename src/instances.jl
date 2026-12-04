"""Stored Float64 bounds for `abs.(u) <= box`, `abs.(H*u) <= slabs`.

`radius` and `delta` retain generation records; the stored box and slab bounds
define the polytope. Empty slab matrices are allowed for small box fixtures.
"""
struct SupportPolytope
    H::Matrix{Float64}
    box::Vector{Float64}
    slabs::Vector{Float64}
    radius::Float64
    delta::Vector{Float64}

    function SupportPolytope(H::AbstractMatrix, box::AbstractVector,
                             slabs::AbstractVector; radius=norm(box),
                             delta=ones(length(slabs)))
        matrix, bounds, widths = Matrix{Float64}(H), Float64.(box), Float64.(slabs)
        factors, r = Float64.(delta), Float64(radius)
        !isempty(bounds) && size(matrix, 2) == length(bounds) &&
            size(matrix, 1) == length(widths) == length(factors) ||
            throw(ArgumentError("polytope dimensions do not match"))
        all(isfinite, matrix) && all(x -> isfinite(x) && x > 0, bounds) &&
            all(x -> isfinite(x) && x > 0, widths) &&
            all(x -> isfinite(x) && x > 0, factors) && isfinite(r) && r > 0 ||
            throw(ArgumentError("polytope coordinates must be finite and bounds positive"))
        return new(matrix, bounds, widths, r, factors)
    end
end

"""A P2 instance on hyperbolic space times a Euclidean space.

Anchor columns store spatial hyperboloid coordinates. Rational centers retain
the exact return-variant cancellation rather than a rounded decimal ratio.
"""
struct P2Problem
    block::Symbol
    d::Int
    q::Int
    m::Int
    anchors::Vector{Matrix{Float64}}
    kappa::Matrix{Float64}
    rho::Vector{Float64}
    centers::Matrix{Rational{BigInt}}
    penalty::Matrix{Float64}
    power::Union{Nothing,Float64}
    linear_s::Float64
    power_a::Float64
    loss::Symbol
    cauchy_c::Float64
    metadata::Dict{String,Any}
    polytopes::Union{Nothing,Vector{SupportPolytope}}
end

# Preserve all pre-robust positional callers and their content identities.
P2Problem(block, d, q, m, anchors, kappa, rho, centers, penalty, power,
          linear_s, power_a, loss, cauchy_c, metadata) =
    P2Problem(block, d, q, m, anchors, kappa, rho, centers, penalty, power,
              linear_s, power_a, loss, cauchy_c, metadata, nothing)

"""
    protocol_seed(; family, d, q, m, base_id, role, pattern="-", facet_factor="-", start_id=0)

The fixed UTF-8, LF-terminated seed record is hashed with SHA-256; its first
eight bytes are interpreted as an unsigned little-endian integer.
"""
function protocol_seed(; family, d, q, m, base_id, role, pattern="-",
                       facet_factor="-", start_id=0)
    values = ("protocol" => "proxgrad-hm-protocol-v1", "master" => 20261030,
              "family" => family, "d" => d, "q" => q, "m" => m,
              "pattern" => pattern, "facet_factor" => facet_factor,
              "base_id" => base_id, "role" => role, "start_id" => start_id)
    canonical = join(("$key=$value\n" for (key, value) in values))
    digest = sha256(codeunits(canonical))
    return sum(UInt64(digest[k]) << (8(k - 1)) for k in 1:8)
end

_instance_rng(family, d, q, m, base_id, role; start_id=0, facet_factor="-") =
    StableRNGs.StableRNG(protocol_seed(; family, d, q, m, base_id, role,
        start_id, facet_factor))

function _record_regeneration!(log, role, amount=0)
    log === nothing && return
    key = string(role)
    log[key] = get(log, key, 0) + amount
    return nothing
end

function _random_direction(rng, dimension; regeneration_log=nothing, role=:direction)
    _record_regeneration!(regeneration_log, role)
    for _ in 1:100
        direction = randn(rng, dimension)
        radius = norm(direction)
        isfinite(radius) && radius > 0 && return direction / radius
        _record_regeneration!(regeneration_log, role, 1)
    end
    error("construction failed for role $role after 100 draws")
end

function _random_rotation(rng, dimension; regeneration_log=nothing, role=:rotation)
    _record_regeneration!(regeneration_log, role)
    for _ in 1:100
        matrix = randn(rng, dimension, dimension)
        if all(isfinite, matrix)
            factor = qr(matrix)
            diagonal = diag(factor.R)
            if all(x -> !iszero(x), diagonal)
                rotation = Matrix(factor.Q) * Diagonal(ifelse.(diagonal .< 0, -1.0, 1.0))
                residual = opnorm(rotation' * rotation - I, Inf)
                isfinite(residual) && residual <= 1e-12 && return rotation
            end
        end
        _record_regeneration!(regeneration_log, role, 1)
    end
    error("construction failed for role $role after 100 draws")
end

# The rows of the Helmert matrix span the zero-sum subspace of R^(d+1).
function _regular_simplex(d)
    vertices = zeros(d, d + 1)
    for i in 1:d
        vertices[i, 1:i] .= 1 / sqrt(i * (i + 1))
        vertices[i, i + 1] = -i / sqrt(i * (i + 1))
    end
    return sqrt((d + 1) / d) .* vertices
end

function _base_parameters(block, base_id)
    if block == :robust
        0 <= base_id <= 3 || throw(ArgumentError("robust base_id must lie in 0:3"))
        return :robust, base_id, 100.0
    end
    block in (:main, :extension, :c1, :cauchy) ||
        throw(ArgumentError("unsupported instance block: $block"))
    limit = block == :main ? 6 : 3
    0 <= base_id <= limit || throw(ArgumentError("base_id must lie in 0:$limit"))
    family = block == :c1 ? :main : block
    source_id = block == :c1 && base_id > 0 ? 2base_id - 1 : base_id
    scale_index = block == :main ? (base_id == 0 ? 1 : cld(base_id, 2)) : max(base_id, 1)
    return family, source_id, Float64(10^(scale_index - 1))
end

"""
    generate_instance(; block=:main, d=2, q=2, m=2, base_id=0, p=1.5, variant=:exit, c=1.0)

Construct one deterministic base instance. Independent role RNGs prevent a
change to one generated array from shifting the other arrays or the starts.
The C1 base `j` shares its base arrays with main base `2j-1`.
"""
function generate_instance(; block=:main, d=2, q=block == :robust ? 20 : 2,
                           m=2, base_id=0, p=1.5, variant=:exit, c=1.0, h=1)
    d > 0 && q > 0 && m > 0 || throw(ArgumentError("d, q and m must be positive"))
    if block == :robust
        d == 2 && q in (20, 100, 1000) && m in (2, 3) && h in (1, 4) ||
            throw(ArgumentError("robust grid requires d=2, q in (20,100,1000), m in (2,3), h in (1,4)"))
    end
    family, source_id, rho0 = _base_parameters(block, base_id)
    block == :c1 && !(1 < p < 2) && throw(ArgumentError("C1 requires 1 < p < 2"))
    block == :c1 && !(variant in (:exit, :return)) &&
        throw(ArgumentError("C1 variant must be :exit or :return"))
    isfinite(c) && c > 0 || throw(ArgumentError("Cauchy c must be positive and finite"))
    facet_factor = block == :robust ? h : "-"
    rng(role) = _instance_rng(family, d, q, m, source_id, role; facet_factor)
    anchor_rng = rng(:anchors)
    regeneration_counts = Dict{String,Int}()
    simplex = _regular_simplex(d)
    anchors = Matrix{Float64}[]
    for _ in 1:m
        rotation = _random_rotation(anchor_rng, d;
            regeneration_log=regeneration_counts, role=:anchor_rotations)
        mu = _random_direction(anchor_rng, d;
            regeneration_log=regeneration_counts, role=:anchor_centers) .* (0.25 + 0.75rand(anchor_rng))
        radius = 0.25 + 0.5rand(anchor_rng)
        tangent = mu .+ radius .* (rotation * simplex)
        push!(anchors, hcat([hyperbolic_exp_origin(v) for v in eachcol(tangent)]...))
    end
    kappa = 0.5 .+ rand(rng(:kappa), d + 1, m)
    kappa ./= sum(kappa; dims=1)
    rho = rho0 .* (0.8 .+ 0.4rand(rng(:rho), m))
    center_rng = rng(:centers)
    center_float = hcat([_random_direction(center_rng, q;
        regeneration_log=regeneration_counts, role=:flat_centers) .*
        ((0.5 + rand(center_rng)) / sqrt(rho0)) for _ in 1:m]...)
    centers = Rational{BigInt}.(center_float)
    penalty = (0.05 .+ 0.15rand(rng(:penalties), q, m)) .* sqrt(rho0 / q)
    linear_s = 0.0
    if block == :c1
        penalty[1, :] .= 0.1sqrt(rho0 / q)
        linear_s = 2penalty[1, 1]
        centers[1, :] .= 0
        if variant == :return
            centers[1, 1] = Rational{BigInt}(linear_s) / Rational{BigInt}(rho[1])
        end
    end
    metadata = Dict{String,Any}("protocol" => "proxgrad-hm-protocol-v1",
        "master" => 20261030, "family" => string(family), "base_id" => base_id,
        "source_base_id" => source_id, "rho0" => rho0,
        "pattern" => "-", "facet_factor" => facet_factor, "variant" => string(variant),
        "regeneration_counts" => regeneration_counts)
    polytopes = nothing
    if block == :robust
        polytope_rng = rng(:polytopes)
        polytopes = SupportPolytope[]
        for _ in 1:m
            radius = (0.05 + 0.15rand(polytope_rng)) * sqrt(rho0)
            H = zeros(h * q, q)
            for row in axes(H, 1)
                H[row, :] = _random_direction(polytope_rng, q;
                    regeneration_log=regeneration_counts, role=:polytope_rows)
            end
            box = fill(radius / sqrt(q), q)
            delta = 0.25 .+ 0.5rand(polytope_rng, h * q)
            push!(polytopes, SupportPolytope(H, box, delta .* box[1]; radius, delta))
        end
    end
    return P2Problem(block, d, q, m, anchors, kappa, rho, centers, penalty,
        block == :c1 ? Float64(p) : nothing, linear_s, 1.0,
        block == :cauchy ? :cauchy : :squared, Float64(c), metadata, polytopes)
end

"""
Generate independently seeded starts; C1 starts have first flat coordinate
exactly zero. An optional `regeneration_log` Dict records per-start rejected
construction draws without changing the instance's identity.
"""
function generate_starts(problem::P2Problem; count=problem.block == :main ? 10 : 5,
                         regeneration_log=nothing)
    count >= 0 || throw(ArgumentError("count must be nonnegative"))
    family = Symbol(problem.metadata["family"])
    base_id = Int(problem.metadata["source_base_id"])
    rho0 = Float64(problem.metadata["rho0"])
    facet_factor = problem.block == :robust ? problem.metadata["facet_factor"] : "-"
    starts = ProductPoint{Float64}[]
    for start_id in 1:count
        hrng = _instance_rng(family, problem.d, problem.q, problem.m, base_id,
                             :start_hyperbolic; start_id, facet_factor)
        zrng = _instance_rng(family, problem.d, problem.q, problem.m, base_id,
                             :start_flat; start_id, facet_factor)
        tangent = _random_direction(hrng, problem.d; regeneration_log,
            role="start_$(start_id)_hyperbolic") .* (0.5 + 1.5rand(hrng))
        z = _random_direction(zrng, problem.q; regeneration_log,
            role="start_$(start_id)_flat") .* ((1 + 2rand(zrng)) / sqrt(rho0))
        problem.block == :c1 && (z[1] = 0.0)
        push!(starts, ProductPoint(hyperbolic_exp_origin(tangent), z))
    end
    return starts
end

"""The twelve robust configurations for one deterministic data base."""
function robust_configurations(; base_id=0)
    base_id isa Integer && 0 <= base_id <= 3 ||
        throw(ArgumentError("robust base_id must lie in 0:3"))
    return [(; block=:robust, d=2, q, m, h, base_id=Int(base_id))
        for q in (20, 100, 1000) for m in (2, 3) for h in (1, 4)]
end

"""The 72 Problem 2 structures, with base zero reserved for warm-up."""
function p2_structures()
    configs = NamedTuple[]
    for q in (2, 20, 100, 1000), m in (2, 3, 5)
        push!(configs, (; block=:main, d=2, q, m, base_id=0))
    end
    for d in (5, 10), q in (20, 100), m in (2, 3)
        push!(configs, (; block=:extension, d, q, m, base_id=0))
    end
    for q in (2, 20, 100), m in (2, 3), p in (1.25, 1.5, 1.75), variant in (:exit, :return)
        push!(configs, (; block=:c1, d=2, q, m, base_id=0, p, variant))
    end
    for d in (2, 5), q in (20, 100), m in (2, 3), c in (0.25, 1.0)
        push!(configs, (; block=:cauchy, d, q, m, base_id=0, c))
    end
    return configs
end
