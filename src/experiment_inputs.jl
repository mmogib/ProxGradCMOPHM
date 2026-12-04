# Explicit preparation and streaming validation of portable benchmark archives.

const EXPERIMENT_INPUT_FORMAT = "proxgrad-hm-benchmark-inputs"
const EXPERIMENT_FILE_LIMIT_BYTES = 100_000_000
const EXPERIMENT_MANIFEST_PATH = "data/benchmark/manifest.json"

_experiment_root() = normpath(joinpath(@__DIR__, ".."))

function _experiment_relative(path)
    path isa AbstractString && !isempty(path) && !isabspath(path) &&
        !occursin(':', path) && !occursin('\\', path) ||
        throw(ArgumentError("benchmark paths must be portable relative paths"))
    all(p -> !isempty(p) && p != "." && p != "..", split(path, '/')) ||
        throw(ArgumentError("benchmark paths may not contain traversal components"))
    return String(path)
end

function _experiment_manifest_path(root, path)
    # Absolute destinations are useful for caller-owned output folders; archive
    # references within the manifest remain relative to the supplied package root.
    return isabspath(path) ? normpath(path) : joinpath(root, _experiment_relative(path))
end

function _experiment_archive_path(path; root)
    path isa AbstractString || throw(ArgumentError("invalid benchmark archive reference"))
    return joinpath(root, _experiment_relative(path))
end

function _experiment_file_hash(path)
    return bytes2hex(open(sha256, path))
end

function _experiment_archive_files(directory; max_file_bytes=EXPERIMENT_FILE_LIMIT_BYTES)
    isdir(directory) && isfile(joinpath(directory, "manifest.json")) ||
        throw(ArgumentError("missing prepared benchmark archive: $directory"))
    files = Dict{String,Any}[]
    for name in sort(readdir(directory))
        _experiment_relative(name)
        path = joinpath(directory, name)
        isfile(path) || throw(ArgumentError("benchmark archives must contain only local files"))
        bytes = filesize(path)
        bytes <= max_file_bytes || throw(ArgumentError(
            "archive file exceeds the $max_file_bytes byte limit; publish it as an external data artifact: $name"))
        push!(files, Dict("path" => name, "bytes" => bytes, "sha256" => _experiment_file_hash(path)))
    end
    return files
end

function _experiment_verify_files(record; root, max_file_bytes=EXPERIMENT_FILE_LIMIT_BYTES)
    directory = _experiment_archive_path(record["path"]; root)
    isdir(directory) || throw(ArgumentError("missing prepared benchmark archive: $(record["path"])"))
    files = record["files"]
    files isa AbstractVector && !isempty(files) || throw(ArgumentError("missing benchmark archive file identities"))
    names = String[]
    for file in files
        name = _experiment_relative(file["path"])
        length(split(name, '/')) == 1 || throw(ArgumentError("archive files must be local filenames"))
        push!(names, name)
        path = joinpath(directory, name)
        isfile(path) || throw(ArgumentError("missing prepared benchmark archive file: $name"))
        bytes = file["bytes"]
        bytes isa Integer && 0 <= bytes <= max_file_bytes && filesize(path) == bytes ||
            throw(ArgumentError("prepared benchmark archive file size mismatch: $name"))
        _experiment_file_hash(path) == file["sha256"] ||
            throw(ArgumentError("prepared benchmark archive checksum mismatch: $name"))
    end
    length(unique(names)) == length(names) && "manifest.json" in names &&
        Set(readdir(directory)) == Set(names) || throw(ArgumentError("prepared archive file list differs from manifest"))
    return normpath(directory)
end

function _experiment_problem_matches(problem, spec)
    problem.block == Symbol(spec["block"]) &&
        (problem.d, problem.q, problem.m) == (spec["d"], spec["q"], spec["m"]) &&
        get(problem.metadata, "base_id", nothing) == spec["base_id"] ||
        throw(ArgumentError("prepared archive differs from its benchmark specification"))
    block = spec["block"]
    if block == "c1"
        problem.power == spec["p"] && get(problem.metadata, "variant", nothing) == spec["variant"] ||
            throw(ArgumentError("prepared C1 archive has a different exponent or variant"))
    elseif block == "cauchy"
        problem.loss == :cauchy && problem.cauchy_c == spec["c"] ||
            throw(ArgumentError("prepared Cauchy archive has a different loss scale"))
    elseif block == "robust"
        get(problem.metadata, "facet_factor", nothing) == spec["h"] && problem.polytopes !== nothing ||
            throw(ArgumentError("prepared robust archive has a different facet factor"))
    end
    return nothing
end

function _experiment_input_record(spec, path, problem, starts, directory; max_file_bytes)
    _experiment_problem_matches(problem, spec)
    length(starts) == spec["starts"] || throw(ArgumentError("prepared archive has a different start count"))
    files = _experiment_archive_files(directory; max_file_bytes)
    return Dict{String,Any}("instance_key" => _experiment_instance_key(spec),
        "instance" => spec, "path" => path, "instance_hash" => instance_hash(problem),
        "start_hashes" => start_hash.(starts), "files" => files,
        "archive_bytes" => sum(f["bytes"] for f in files),
        "max_file_bytes" => maximum(f["bytes"] for f in files))
end

function _experiment_manifest_checksum(manifest)
    return _experiment_hash(Dict{String,Any}(k => v for (k, v) in manifest if k != "sha256"))
end

function _experiment_validate_manifest(manifest)
    get(manifest, "format", nothing) == EXPERIMENT_INPUT_FORMAT && get(manifest, "version", nothing) == 1 ||
        throw(ArgumentError("unsupported benchmark input manifest"))
    get(manifest, "sha256", nothing) == _experiment_manifest_checksum(manifest) ||
        throw(ArgumentError("benchmark manifest checksum mismatch"))
    inputs = manifest["inputs"]
    inputs isa AbstractVector && length(inputs) == manifest["instances"] ||
        throw(ArgumentError("benchmark manifest instance count mismatch"))
    isempty(inputs) && throw(ArgumentError("benchmark manifest has no inputs"))
    length(unique(r["instance_key"] for r in inputs)) == length(inputs) ||
        throw(ArgumentError("duplicate benchmark manifest instance"))
    pairs = 0
    for record in inputs
        spec = _experiment_enrich_spec(record)
        _experiment_instance_key(spec) == record["instance_key"] && spec == record["instance"] ||
            throw(ArgumentError("benchmark manifest logical instance mismatch"))
        hashes = record["start_hashes"]
        length(hashes) == spec["starts"] || throw(ArgumentError("benchmark manifest start count mismatch"))
        all(s -> s isa AbstractString && occursin(r"^[0-9a-f]{64}$", s),
            vcat([record["instance_hash"]], hashes)) || throw(ArgumentError("invalid benchmark content identity"))
        record["archive_bytes"] == sum(f["bytes"] for f in record["files"]) &&
            record["max_file_bytes"] == maximum(f["bytes"] for f in record["files"]) ||
            throw(ArgumentError("benchmark manifest archive size mismatch"))
        pairs += length(hashes)
    end
    manifest["pairs"] == pairs && manifest["l1_instances"] == count(r -> r["instance"]["block"] != "robust", inputs) &&
        manifest["robust_instances"] == count(r -> r["instance"]["block"] == "robust", inputs) &&
        manifest["total_archive_bytes"] == sum(r["archive_bytes"] for r in inputs) &&
        manifest["max_archive_file_bytes"] == maximum(r["max_file_bytes"] for r in inputs) &&
        0 < manifest["file_limit_bytes"] <= EXPERIMENT_FILE_LIMIT_BYTES &&
        manifest["max_archive_file_bytes"] <= manifest["file_limit_bytes"] ||
        throw(ArgumentError("benchmark manifest aggregate counts or sizes mismatch"))
    return manifest
end

"""
    read_experiment_manifest(; root, path="data/benchmark/manifest.json", verify=true)

Read the frozen input list. Verification streams file checksums one file at a
time without loading problem arrays. It never generates or repairs an archive.
"""
function read_experiment_manifest(; root=_experiment_root(), path=EXPERIMENT_MANIFEST_PATH, verify=true)
    source = _experiment_manifest_path(root, path)
    isfile(source) || throw(ArgumentError("missing benchmark input manifest; run explicit input preparation first"))
    manifest = _experiment_validate_manifest(JSON.parsefile(source))
    if verify
        for record in manifest["inputs"]
            _experiment_verify_files(record; root, max_file_bytes=manifest["file_limit_bytes"])
        end
    end
    return manifest
end

"""Load exactly one checked archive; callers control its lifetime and memory use."""
function experiment_input(record; root=_experiment_root(), load_fn=load_instance)
    value = _experiment_json(record)
    spec = _experiment_enrich_spec(value)
    _experiment_instance_key(spec) == value["instance_key"] ||
        throw(ArgumentError("benchmark input logical identity mismatch"))
    directory = _experiment_verify_files(value; root)
    problem, starts = load_fn(abspath(directory))
    _experiment_problem_matches(problem, spec)
    instance_hash(problem) == value["instance_hash"] && start_hash.(starts) == value["start_hashes"] &&
        length(starts) == spec["starts"] || throw(ArgumentError("benchmark archive content identities differ"))
    return problem, starts
end

function _experiment_generate(spec; instance_fn, starts_fn)
    numerical = _experiment_numerical_spec(spec)
    kwargs = Dict{Symbol,Any}(Symbol(k) => (k in ("block", "variant") ? Symbol(v) : v)
        for (k, v) in numerical)
    problem = instance_fn(; kwargs...)
    starts = starts_fn(problem; count=spec["starts"])
    return problem, starts
end

function _experiment_robust_input(spec; root, robust_fn)
    config = (; block=:robust, d=spec["d"], q=spec["q"], m=spec["m"], h=spec["h"], base_id=spec["base_id"])
    input = robust_fn(config; root)
    return input.problem, input.starts, input.record.path, input.path
end

"""
    prepare_experiment_inputs(; root, path, records=experiment_grid(), ...)

Prepare the reported l1 archives with the existing deterministic generator and
verify robust archives against their checked catalog. Matching archives resume
without regeneration. An existing frozen manifest must match the requested
specifications and generator bytes exactly. Each file is limited to 100 MB.

`instance_fn`, `starts_fn`, and `robust_fn` allow small deterministic fixtures;
only this explicit preparation API can invoke the generators.
"""
function prepare_experiment_inputs(; root=_experiment_root(), path=EXPERIMENT_MANIFEST_PATH,
        records=experiment_grid(), max_file_bytes=EXPERIMENT_FILE_LIMIT_BYTES,
        instance_fn=generate_instance, starts_fn=generate_starts, robust_fn=load_robust_input)
    max_file_bytes isa Integer && 0 < max_file_bytes <= EXPERIMENT_FILE_LIMIT_BYTES ||
        throw(ArgumentError("invalid archive file limit"))
    specs = sort!([_experiment_enrich_spec(r) for r in records]; by=_experiment_instance_key)
    !isempty(specs) && length(unique(_experiment_instance_key(s) for s in specs)) == length(specs) ||
        throw(ArgumentError("benchmark inputs must be nonempty and unique"))
    generator = _experiment_file_hash(joinpath(@__DIR__, "instances.jl"))
    destination = _experiment_manifest_path(root, path)
    if isfile(destination)
        frozen = read_experiment_manifest(; root, path)
        frozen["file_limit_bytes"] == max_file_bytes && frozen["generator_source_sha256"] == generator &&
            [r["instance"] for r in frozen["inputs"]] == specs ||
            throw(ArgumentError("refusing to change a frozen benchmark input manifest"))
        return frozen
    end
    inputs = Dict{String,Any}[]
    for spec in specs
        if spec["block"] == "robust"
            problem, starts, reference, directory = _experiment_robust_input(spec; root, robust_fn)
            push!(inputs, _experiment_input_record(spec, reference, problem, starts, directory; max_file_bytes))
        else
            reference = "data/benchmark/l1/$(_experiment_instance_key(spec))"
            directory = joinpath(root, reference)
            if ispath(directory)
                isdir(directory) && isfile(joinpath(directory, "manifest.json")) ||
                    throw(ArgumentError("incomplete benchmark archive destination: $reference"))
                problem, starts = load_instance(abspath(directory))
            else
                problem, starts = _experiment_generate(spec; instance_fn, starts_fn)
                save_instance(abspath(directory), problem, starts)
            end
            push!(inputs, _experiment_input_record(spec, reference, problem, starts, directory; max_file_bytes))
        end
    end
    manifest = Dict{String,Any}("format" => EXPERIMENT_INPUT_FORMAT, "version" => 1,
        "inputs" => inputs, "instances" => length(inputs),
        "pairs" => sum(length(i["start_hashes"]) for i in inputs),
        "l1_instances" => count(s -> s["block"] != "robust", specs),
        "robust_instances" => count(s -> s["block"] == "robust", specs),
        "file_limit_bytes" => Int(max_file_bytes),
        "total_archive_bytes" => sum(i["archive_bytes"] for i in inputs),
        "max_archive_file_bytes" => maximum(i["max_file_bytes"] for i in inputs),
        "generator_source_sha256" => generator)
    manifest["sha256"] = _experiment_manifest_checksum(manifest)
    _experiment_validate_manifest(manifest)
    _write_robust_json(destination, manifest)
    return manifest
end
