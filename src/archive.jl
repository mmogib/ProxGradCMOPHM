# A versioned, language-neutral archive: JSON metadata and checked Float64 blobs.

function _canonical_json(value)
    if value isa BigFloat
        encoded = Dict{String,Any}("type" => "BigFloat", "precision_bits" => precision(value))
        if isfinite(value)
            exact = _exact_rational(value)
            encoded["numerator"] = string(numerator(exact))
            encoded["denominator"] = string(denominator(exact))
            encoded["negative_zero"] = iszero(value) && signbit(value)
        else
            encoded["value"] = string(value)
        end
        return _canonical_json(encoded)
    elseif value isa Rational
        return _canonical_json(Dict("type" => "rational",
            "numerator" => string(numerator(value)), "denominator" => string(denominator(value))))
    elseif value isa NamedTuple
        return _canonical_json(Dict(string(k) => v for (k, v) in pairs(value)))
    elseif value isa AbstractDict
        keys_sorted = sort(collect(keys(value)); by=string)
        return "{" * join((JSON.json(string(k)) * ":" * _canonical_json(value[k])
                           for k in keys_sorted), ",") * "}"
    elseif value isa AbstractArray || value isa Tuple
        return "[" * join((_canonical_json(v) for v in value), ",") * "]"
    elseif value isa Symbol
        return JSON.json(string(value))
    else
        return JSON.json(value)
    end
end

function _float64_bytes(values)
    io = IOBuffer()
    for value in values
        write(io, htol(reinterpret(UInt64, Float64(value))))
    end
    return take!(io)
end

function _problem_arrays(problem)
    arrays = Pair{String,Any}["anchor_$i" => a for (i, a) in enumerate(problem.anchors)]
    append!(arrays, ["kappa" => problem.kappa, "rho" => problem.rho,
                     "penalty" => problem.penalty])
    if problem.polytopes !== nothing
        length(problem.polytopes) == problem.m ||
            throw(ArgumentError("one support polytope is required per objective"))
        for (i, polytope) in enumerate(problem.polytopes)
            length(polytope.box) == problem.q ||
                throw(ArgumentError("polytope dimension differs from the flat dimension"))
            prefix = "polytope_$(i)_"
            append!(arrays, [prefix * "H" => polytope.H, prefix * "box" => polytope.box,
                prefix * "slabs" => polytope.slabs, prefix * "delta" => polytope.delta,
                prefix * "radius" => [polytope.radius]])
        end
    end
    return arrays
end

function _problem_metadata(problem)
    centers = Dict("shape" => [problem.q, problem.m], "values" => [
        Dict("type" => "rational", "numerator" => string(numerator(x)),
             "denominator" => string(denominator(x))) for x in problem.centers])
    result = Dict{String,Any}("block" => string(problem.block), "d" => problem.d,
        "q" => problem.q, "m" => problem.m, "centers" => centers,
        "power" => problem.power, "linear_s" => problem.linear_s,
        "power_a" => problem.power_a, "loss" => string(problem.loss),
        "cauchy_c" => problem.cauchy_c, "metadata" => problem.metadata)
    if problem.polytopes !== nothing
        result["polytopes"] = [Dict("rows" => size(polytope.H, 1))
            for polytope in problem.polytopes]
    end
    return result
end

"""Full content identity of the instance, including exact rational centers."""
function instance_hash(problem::P2Problem)
    content = _problem_metadata(problem)
    content["arrays"] = [Dict("name" => name, "shape" => collect(size(array)),
        "sha256" => bytes2hex(sha256(_float64_bytes(array))))
        for (name, array) in _problem_arrays(problem)]
    return bytes2hex(sha256("proxgrad-hm-instance-v1\n" * _canonical_json(content)))
end

"""Full identity of the dimensions and stored coordinates of one start."""
function start_hash(point::ProductPoint)
    io = IOBuffer()
    write(io, "proxgrad-hm-start-v1\n$(length(point.s))\n$(length(point.z))\n")
    write(io, _float64_bytes(point.s), _float64_bytes(point.z))
    return bytes2hex(sha256(take!(io)))
end

"""
    resolve_archive_path(path)

Resolve a repository-relative archive path independently of the working
directory. Absolute paths support temporary test fixtures.
"""
function resolve_archive_path(path::AbstractString)
    startswith(path, "artifact:") &&
        throw(ArgumentError("robust artifact archives are no longer supported: $path"))
    isabspath(path) && return normpath(path)
    root = normpath(joinpath(@__DIR__, ".."))
    destination = normpath(joinpath(root, path))
    relative = relpath(destination, root)
    !isabspath(relative) && first(splitpath(relative)) != ".." ||
        throw(ArgumentError("relative archive paths must stay inside the repository"))
    return destination
end

"""
    save_instance(path, problem, starts)

Write a manifest and little-endian Float64 blobs. Existing matching archives
are accepted; a different archive is never overwritten.
"""
function save_instance(path::AbstractString, problem::P2Problem, starts;
                       start_regenerations=Dict{String,Int}(), generation_provenance=nothing)
    if problem.block == :robust
        generation_provenance === nothing &&
            (generation_provenance = _robust_generation_provenance())
        _validate_robust_provenance(generation_provenance)
    end
    destination = resolve_archive_path(path)
    identity = instance_hash(problem)
    hashes = start_hash.(starts)
    if ispath(destination)
        isfile(joinpath(destination, "manifest.json")) ||
            throw(ArgumentError("archive destination already exists"))
        old_problem, old_starts = load_instance(destination)
        instance_hash(old_problem) == identity && start_hash.(old_starts) == hashes ||
            throw(ArgumentError("refusing to overwrite a different archive"))
        if problem.block == :robust
            old_manifest = JSON.parsefile(joinpath(destination, "manifest.json"))
            _check_robust_generation_environment(old_manifest["generation_provenance"],
                generation_provenance)
        end
        return destination
    end
    mkpath(dirname(destination))
    temporary = mktempdir(dirname(destination))
    try
        arrays = _problem_arrays(problem)
        for (i, point) in enumerate(starts)
            length(point.s) == problem.d && length(point.z) == problem.q ||
                throw(ArgumentError("start dimensions do not match the instance"))
            push!(arrays, "start_$(i)_s" => point.s, "start_$(i)_z" => point.z)
        end
        blobs = Dict{String,Any}[]
        for (name, array) in arrays
            bytes = _float64_bytes(array)
            filename = name * ".f64le"
            write(joinpath(temporary, filename), bytes)
            push!(blobs, Dict("name" => name, "path" => filename,
                "shape" => collect(size(array)), "sha256" => bytes2hex(sha256(bytes))))
        end
        manifest = Dict("format" => "proxgrad-hm-instance", "version" => 1,
            "encoding" => "float64-little-endian", "instance_hash" => identity,
            "start_hashes" => hashes, "problem" => _problem_metadata(problem), "blobs" => blobs,
            "start_regenerations" => start_regenerations)
        if problem.block == :robust
            manifest["generation_provenance"] = generation_provenance
            manifest["generation_provenance_sha256"] =
                bytes2hex(sha256(_canonical_json(generation_provenance)))
        end
        write(joinpath(temporary, "manifest.json"), _canonical_json(manifest) * "\n")
        mv(temporary, destination)
    finally
        isdir(temporary) && rm(temporary; recursive=true)
    end
    return destination
end

"""Load an archive only after checking every blob, dimension and content identity."""
function load_instance(path::AbstractString)
    directory = resolve_archive_path(path)
    manifest = JSON.parsefile(joinpath(directory, "manifest.json"))
    get(manifest, "format", nothing) == "proxgrad-hm-instance" &&
    get(manifest, "version", nothing) == 1 &&
    get(manifest, "encoding", nothing) == "float64-little-endian" ||
        throw(ArgumentError("unsupported archive format, version or encoding"))
    info = manifest["problem"]
    if get(info, "block", nothing) == "robust"
        _validate_robust_provenance(get(manifest, "generation_provenance", nothing),
            get(manifest, "generation_provenance_sha256", ""))
    end
    d, q, m = Int(info["d"]), Int(info["q"]), Int(info["m"])
    d > 0 && q > 0 && m > 0 || throw(ArgumentError("invalid problem dimensions"))
    expected_shapes = Dict{String,Vector{Int}}("anchor_$i" => [d, d + 1] for i in 1:m)
    merge!(expected_shapes, Dict("kappa" => [d + 1, m], "rho" => [m], "penalty" => [q, m]))
    polytope_info = get(info, "polytopes", nothing)
    if polytope_info !== nothing
        info["block"] == "robust" && polytope_info isa AbstractVector &&
            length(polytope_info) == m || throw(ArgumentError("invalid polytope metadata"))
        for i in 1:m
            rows = get(polytope_info[i], "rows", nothing)
            rows isa Integer && rows >= 0 || throw(ArgumentError("invalid polytope row count"))
            prefix = "polytope_$(i)_"
            merge!(expected_shapes, Dict(prefix * "H" => [Int(rows), q],
                prefix * "box" => [q], prefix * "slabs" => [Int(rows)],
                prefix * "delta" => [Int(rows)], prefix * "radius" => [1]))
        end
    elseif info["block"] == "robust"
        throw(ArgumentError("robust archives must contain support polytopes"))
    end
    for i in eachindex(manifest["start_hashes"])
        expected_shapes["start_$(i)_s"] = [d]
        expected_shapes["start_$(i)_z"] = [q]
    end
    length(manifest["blobs"]) == length(expected_shapes) ||
        throw(ArgumentError("archive has an unexpected number of blobs"))
    arrays = Dict{String,Any}()
    for blob in manifest["blobs"]
        filename = blob["path"]
        filename isa AbstractString && occursin(r"^[A-Za-z0-9_]+\.f64le$", filename) ||
            throw(ArgumentError("blob paths must be local filenames"))
        name = blob["name"]
        haskey(expected_shapes, name) && blob["shape"] == expected_shapes[name] ||
            throw(ArgumentError("invalid blob name or dimensions: $name"))
        shape = expected_shapes[name]
        file = joinpath(directory, filename)
        isfile(file) || throw(ArgumentError("missing archive blob: $filename"))
        expected_size = 8prod(BigInt.(shape))
        filesize(file) == expected_size || throw(ArgumentError("invalid blob size: $filename"))
        bytes = read(joinpath(directory, filename))
        bytes2hex(sha256(bytes)) == blob["sha256"] ||
            throw(ArgumentError("archive checksum mismatch: $filename"))
        io = IOBuffer(bytes)
        values = [reinterpret(Float64, ltoh(read(io, UInt64))) for _ in 1:prod(shape)]
        all(isfinite, values) || throw(ArgumentError("nonfinite archive coordinates"))
        haskey(arrays, blob["name"]) && throw(ArgumentError("duplicate blob name"))
        arrays[blob["name"]] = reshape(values, shape...)
    end
    Int.(info["centers"]["shape"]) == [q, m] || throw(ArgumentError("invalid centers shape"))
    rational_values = Rational{BigInt}[]
    for value in info["centers"]["values"]
        value["type"] == "rational" || throw(ArgumentError("invalid center encoding"))
        push!(rational_values, parse(BigInt, value["numerator"]) // parse(BigInt, value["denominator"]))
    end
    centers = reshape(rational_values, q, m)
    anchors = [Matrix{Float64}(arrays["anchor_$i"]) for i in 1:m]
    all(size(a) == (d, d + 1) for a in anchors) &&
    size(arrays["kappa"]) == (d + 1, m) && length(arrays["rho"]) == m &&
    size(arrays["penalty"]) == (q, m) || throw(ArgumentError("invalid instance array dimensions"))
    power = info["power"] === nothing ? nothing : Float64(info["power"])
    polytopes = polytope_info === nothing ? nothing : [SupportPolytope(
        Matrix{Float64}(arrays["polytope_$(i)_H"]), vec(arrays["polytope_$(i)_box"]),
        vec(arrays["polytope_$(i)_slabs"]); radius=only(arrays["polytope_$(i)_radius"]),
        delta=vec(arrays["polytope_$(i)_delta"])) for i in 1:m]
    problem = P2Problem(Symbol(info["block"]), d, q, m, anchors,
        Matrix{Float64}(arrays["kappa"]), vec(arrays["rho"]), centers,
        Matrix{Float64}(arrays["penalty"]), power, Float64(info["linear_s"]),
        Float64(info["power_a"]), Symbol(info["loss"]), Float64(info["cauchy_c"]),
        Dict{String,Any}(info["metadata"]), polytopes)
    instance_hash(problem) == manifest["instance_hash"] ||
        throw(ArgumentError("instance content identity mismatch"))
    starts = ProductPoint{Float64}[]
    for i in eachindex(manifest["start_hashes"])
        point = ProductPoint(vec(arrays["start_$(i)_s"]), vec(arrays["start_$(i)_z"]))
        length(point.s) == d && length(point.z) == q || throw(ArgumentError("invalid start dimensions"))
        start_hash(point) == manifest["start_hashes"][i] ||
            throw(ArgumentError("start content identity mismatch"))
        push!(starts, point)
    end
    return problem, starts
end
