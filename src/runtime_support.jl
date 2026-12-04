# Runtime identities, certificate decoding and shared backend warm-up.

function _runtime_backend_warmup()
    setprecision(BigFloat, 128) do
        data = L1Model(BigFloat[1 0 -1; 0 1 -1],
            BigFloat[0.2 -0.1 0.1; -0.1 0.2 0.1],
            fill(BigFloat("0.1"), 2, 3), BigFloat[0.2, -0.1], BigFloat(1))
        direction, weights, iterations = _clarabel_candidate(data, BigFloat("1e-7"), 30.0)
        lower, _, upper, _ = certify_direction(data, direction, weights; bits=128)
        return (status=:warmed, backend=:clarabel_bigfloat, inner_iters=iterations,
                lower=string(lower), upper=string(upper))
    end
end

"""Reject runtime drift before any measured solve."""
function runtime_guard(; julia_version=VERSION, julia_threads=Threads.nthreads(),
        blas_threads=BLAS.get_num_threads(), solver_threads=1)
    julia_version == v"1.10.12" ||
        throw(ArgumentError("experiments require Julia 1.10.12 exactly; got $julia_version"))
    julia_threads == 1 || throw(ArgumentError("start Julia with --threads=1"))
    blas_threads == 1 || throw(ArgumentError("experiments require one BLAS thread"))
    solver_threads == 1 || throw(ArgumentError("experiments require one solver thread"))
    return nothing
end

function _runtime_source_tree_hash(root)
    paths = String[]
    isfile(joinpath(root, "Project.toml")) && push!(paths, "Project.toml")
    for directory in ("src", "scripts")
        isdir(joinpath(root, directory)) || continue
        for (current, _, files) in walkdir(joinpath(root, directory))
            for file in files
                endswith(file, ".jl") || continue
                push!(paths, replace(relpath(joinpath(current, file), root), '\\'=>'/'))
            end
        end
    end
    io = IOBuffer()
    write(io, "proxgrad-hm-source-tree-v1\n")
    for relative in sort(paths)
        path_bytes = codeunits(relative)
        bytes = read(joinpath(root, relative))
        write(io, string(length(path_bytes)), ":", path_bytes,
              string(length(bytes)), ":", bytes)
    end
    return bytes2hex(sha256(take!(io)))
end

"""Read runtime, exact production source bytes, and committed manifest metadata."""
function runtime_environment(; root=pkgdir(@__MODULE__))
    manifest_path = joinpath(root, "Manifest.toml")
    isfile(manifest_path) || throw(ArgumentError("a committed Manifest.toml is required"))
    metadata = TOML.parsefile(manifest_path)
    versions = Dict{String,String}()
    for (name, entries) in get(metadata, "deps", Dict())
        for entry in (entries isa AbstractVector ? entries : [entries])
            haskey(entry, "version") && (versions[name] = string(entry["version"]))
        end
    end
    return (julia=string(VERSION), manifest_julia=get(metadata, "julia_version", "unknown"),
        manifest_sha256=bytes2hex(sha256(read(manifest_path))), package_versions=versions,
        source_tree_hash=_runtime_source_tree_hash(root),
        source_hash_policy="sha256_length_prefixed_relative_path_and_bytes_v1",
        julia_threads=Threads.nthreads(), blas_threads=BLAS.get_num_threads(), solver_threads=1,
        blas=string(BLAS.get_config()), cpu=Sys.CPU_NAME, machine=Sys.MACHINE,
        word_size=Sys.WORD_SIZE, kernel=string(Sys.KERNEL), gc_policy="included",
        timer="monotonic_wall_seconds", assessment_timing="excluded_from_time_total",
        fresh_state=true, warmup_policy="base_zero_two_updates_m2_m3_main_m5_and_clarabel_bigfloat", warmup_maxiter=2,
        method_order="logical_case_seeded_balanced_rotations_v1", repetitions=3,
        purpose="scientific_runtime")
end

function _runtime_exact_rational(value)
    if value isa Real
        isfinite(value) || throw(ArgumentError("certificate numbers must be finite"))
        try
            return _exact_rational(value)
        catch
            throw(ArgumentError("certificate number has no exact rational representation"))
        end
    elseif value isa AbstractString
        matched = match(r"^([+-]?)([0-9]*)(?:\.([0-9]*))?(?:[eE]([+-]?[0-9]+))?$", strip(value))
        matched === nothing && throw(ArgumentError("invalid decimal certificate number"))
        whole = matched.captures[2]
        fraction = something(matched.captures[3], "")
        isempty(whole) && isempty(fraction) && throw(ArgumentError("decimal number needs digits"))
        numerator = parse(BigInt, whole * fraction)
        matched.captures[1] == "-" && (numerator = -numerator)
        exponent = try
            parse(Int, something(matched.captures[4], "0"))
        catch
            throw(ArgumentError("invalid decimal exponent"))
        end
        scale = try
            Base.checked_sub(exponent, length(fraction))
        catch
            throw(ArgumentError("decimal exponent is out of range"))
        end
        iszero(numerator) && return big(0)//big(1)
        scale == typemin(Int) && throw(ArgumentError("decimal exponent is out of range"))
        return scale >= 0 ? (numerator * big(10)^scale)//big(1) :
                            numerator//(big(10)^(-scale))
    elseif value isa AbstractDict || value isa NamedTuple
        record = _storage_row(value)
        get(record, "type", nothing) in ("BigFloat", "rational") ||
            throw(ArgumentError("unsupported encoded certificate number"))
        numerator, denominator = try
            (parse(BigInt, string(record["numerator"])),
             parse(BigInt, string(record["denominator"])))
        catch
            throw(ArgumentError("encoded certificate number needs exact integer parts"))
        end
        iszero(denominator) && throw(ArgumentError("certificate denominator must be nonzero"))
        return numerator//denominator
    end
    throw(ArgumentError("unsupported certificate number"))
end

function _robust_backend_warmup()
    poly = SupportPolytope(Matrix{Float64}(I, 2, 2), ones(2), fill(0.5, 2))
    z = [0.125, -0.25]
    support = solve_support(poly, z; gap_abs=1e-10, time_limit=120.0)
    native_iterations = Union{Nothing,Int}[]
    native_diagnostics = Dict{Symbol,Any}[]
    bigfloat_iterations = Int[]
    for m in (2, 3)
        G = m == 2 ? [1.0 -1.0; 0.5 -0.25] : [1.0 -1.0 0.0; 0.5 -0.25 1.0]
        h = fill(0.125, 2, m)
        data = RobustModel(G, h, z, 1.0, fill(poly, m))
        diagnostics=Dict{Symbol,Any}()
        direction,weights,witness,iterations = _native_compact_candidate(
            data,fill(Float64(support.upper),m),1e-7,120.0;diagnostics)
        lower,_,upper,_=certify_direction(data,direction,weights;bits=128,witness)
        diagnostics[:certificate_gap]=_gap(lower,upper)
        diagnostics[:certificate_gap]<=1e-7 || error("native warm-up candidate certificate gap unresolved")
        push!(native_diagnostics,diagnostics)
        push!(native_iterations, iterations)
        setprecision(BigFloat, 128) do
            point, multipliers, support_iterations = _clarabel_support_candidate(
                poly, BigFloat.(z), BigFloat("1e-10"), 120.0)
            certify_support(poly, BigFloat.(z), point, multipliers; bits=128)
            precise = RobustModel(BigFloat.(G), BigFloat.(h), BigFloat.(z), BigFloat(1), fill(poly, m))
            _, _, _, compact_iterations = _clarabel_compact_candidate(
                precise, fill(BigFloat(support.upper), m), BigFloat("1e-7"), 120.0)
            push!(bigfloat_iterations, support_iterations + compact_iterations)
        end
    end
    return (status=:warmed, support=:highs_ipm_and_bigfloat, compact=:clarabel_float64_and_bigfloat,
            native_inner_iters=native_iterations, bigfloat_inner_iters=bigfloat_iterations,
            native_diagnostics=native_diagnostics)
end

function _readonly_db(path)
    isfile(path) || throw(ArgumentError("database does not exist: $path"))
    encoded=replace(replace(abspath(path),'\\'=>'/'),"%"=>"%25","?"=>"%3F","#"=>"%23")
    db=SQLite.DB("file:"*encoded*"?mode=ro")
    if SQLite.C.sqlite3_db_readonly(db.handle,"main")!=1
        DBInterface.close!(db)
        throw(ArgumentError("SQLite did not enforce read-only access"))
    end
    db
end

# Exact numerical evidence checks shared by measurements and rate readers.
_runtime_get(row,key,default=nothing)=get(_storage_row(row),string(key),default)

function _runtime_certificate_ok(row, config)
    # Invocation events describe candidate generation and continuation work;
    # certification belongs to the final snapshot of each logical problem.
    models = _runtime_get(get(row, "metrics", Dict()), :model_problems_detail, [])
    isempty(models) && return false
    gap_abs, gap_rel = try
        (_runtime_exact_rational(config.gap_abs), _runtime_exact_rational(config.gap_rel))
    catch
        return false
    end
    for model in models
        string(_runtime_get(model, :status, "")) == "certified" || return false
        lower, upper, reported_gap, beta = try
            (_runtime_exact_rational(_runtime_get(model, :lower)),
             _runtime_exact_rational(_runtime_get(model, :upper)),
             _runtime_get(model, :gap) === nothing ? nothing :
                _runtime_exact_rational(_runtime_get(model, :gap)),
             _runtime_exact_rational(_runtime_get(model, :beta, config.beta)))
        catch
            return false
        end
        lower <= upper || return false
        phase = string(_runtime_get(model, :phase, "native"))
        gap = upper - lower
        if reported_gap !== nothing
            reported_gap >= 0 || return false
            gap = max(gap, reported_gap)
        end
        gap <= gap_abs || return false
        if phase == "native" && beta != 1
            upper <= 0 || return false
            gap <= gap_rel * (-upper) || return false
        end
    end
    return true
end

_comparator_json(value)=value===nothing || ismissing(value) ? nothing :
    value isa AbstractString ? JSON.parse(value) : value

"""Independently recheck the stored outward skip witness with exact rationals."""
function _comparator_skip_valid(witness;configured_tolerance=nothing)
    try
        beta=_runtime_exact_rational(_runtime_get(witness,:beta))
        upper=_runtime_exact_rational(_runtime_get(witness,:upper,_runtime_get(witness,:native_upper)))
        lower=_runtime_exact_rational(_runtime_get(witness,:lower))
        tolerance=_runtime_exact_rational(_runtime_get(witness,:tolerance))
        beta>0 && lower>tolerance && lower<=min(1,inv(beta))*(-upper) &&
            (configured_tolerance===nothing || tolerance==_runtime_exact_rational(configured_tolerance))
    catch
        false
    end
end

function _comparator_bound_pair(value)
    value=_comparator_json(value)
    value isa AbstractVector || value isa Tuple || return nothing
    length(value)==2 || return nothing
    try
        pair=(_runtime_exact_rational(value[1]),_runtime_exact_rational(value[2]))
        pair[1]<=pair[2] ? pair : nothing
    catch
        nothing
    end
end

"""Link terminal success to a certified common-reference snapshot at that iterate."""
function _comparator_reference_proof(models,row,iterate,crit_upper)
    references=filter(models) do model
        try
            string(_runtime_get(model,:status))=="certified" &&
                string(_runtime_get(model,:phase)) in ("native","assessment") &&
                _runtime_exact_rational(_runtime_get(model,:beta))==1 &&
                _runtime_exact_rational(_runtime_get(model,:k))==iterate
        catch
            false
        end
    end
    config=P2Config(;gap_abs=row["gap_abs"],gap_rel=row["gap_rel"],tolerance=row["tolerance"])
    valid=any(references) do model
        try
            _runtime_certificate_ok(Dict("metrics"=>Dict("model_problems_detail"=>[model])),config) || return false
            lower=_runtime_exact_rational(_runtime_get(model,:lower))
            lower<=0 && -lower<=_runtime_exact_rational(row["tolerance"]) &&
                _runtime_exact_rational(_comparator_json(crit_upper))==-lower
        catch
            false
        end
    end
    (;snapshots=length(references),valid)
end

function _comparator_exact_point_equal(a,b)
    try
        a,b=_comparator_json(a),_comparator_json(b)
        a isa AbstractDict && b isa AbstractDict || return false
        for key in ("s","z")
            av,bv=a[key],b[key]
            length(av)==length(bv) || return false
            all(_runtime_exact_rational(x)==_runtime_exact_rational(y) for (x,y) in zip(av,bv)) || return false
        end
        true
    catch
        false
    end
end
