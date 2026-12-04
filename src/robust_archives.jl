# Explicit input preparation and read-only runtime resolution for robust data.

const RobustArchiveConfig = NamedTuple{(:block, :d, :q, :m, :h, :base_id),
    Tuple{Symbol,Int,Int,Int,Int,Int}}
const ROBUST_CATALOG_FORMAT = "proxgrad-hm-robust-catalog"
const ROBUST_DATA_PROTOCOL = "proxgrad-hm-robust-data-v1"

function _robust_preparation_runtime_guard(; julia_version=VERSION,
                                           julia_threads=Threads.nthreads())
    julia_version == v"1.10.12" ||
        throw(ArgumentError("robust input preparation requires Julia 1.10.12 exactly; got $julia_version"))
    julia_threads == 1 || throw(ArgumentError("robust input preparation requires --threads=1"))
    return nothing
end

function _robust_generation_provenance(; root=_robust_package_root())
    manifest = joinpath(root, "Manifest.toml")
    isfile(manifest) || throw(ArgumentError("robust input generation requires Manifest.toml"))
    return Dict("format" => "proxgrad-hm-data-generation", "version" => 1,
        "protocol" => "proxgrad-hm-protocol-v1", "generator_protocol" => ROBUST_DATA_PROTOCOL,
        "julia_version" => string(VERSION), "manifest_sha256" => bytes2hex(sha256(read(manifest))),
        "generator_source_sha256" => bytes2hex(sha256(read(joinpath(@__DIR__, "instances.jl")))),
        "generator_source_hash_policy" => "descriptive_only")
end

function _validate_robust_provenance(provenance, checksum=nothing)
    provenance isa AbstractDict && get(provenance, "format", nothing) == "proxgrad-hm-data-generation" &&
        get(provenance, "version", nothing) == 1 &&
        get(provenance, "protocol", nothing) == "proxgrad-hm-protocol-v1" &&
        get(provenance, "generator_protocol", nothing) == ROBUST_DATA_PROTOCOL &&
        get(provenance, "julia_version", nothing) == "1.10.12" ||
        throw(ArgumentError("invalid robust generation provenance"))
    for field in ("manifest_sha256", "generator_source_sha256")
        value = get(provenance, field, nothing)
        value isa AbstractString && occursin(r"^[0-9a-f]{64}$", value) ||
            throw(ArgumentError("invalid robust generation provenance checksum: $field"))
    end
    get(provenance, "generator_source_hash_policy", nothing) == "descriptive_only" ||
        throw(ArgumentError("unsupported generator source provenance policy"))
    checksum === nothing || bytes2hex(sha256(_canonical_json(provenance))) == checksum ||
        throw(ArgumentError("robust generation provenance checksum mismatch"))
    return provenance
end

function _check_robust_generation_environment(old, new)
    _validate_robust_provenance(old)
    _validate_robust_provenance(new)
    all(old[key] == new[key] for key in ("protocol", "generator_protocol",
        "julia_version", "manifest_sha256")) ||
        throw(ArgumentError("refusing to mix robust inputs from different generation environments"))
    return old
end

function _robust_config(config)
    Symbol(config.block) == :robust || throw(ArgumentError("expected a robust configuration"))
    all(getproperty(config, key) isa Integer for key in (:d, :q, :m, :h, :base_id)) ||
        throw(ArgumentError("robust configuration dimensions and identifiers must be integers"))
    value = RobustArchiveConfig((:robust, Int(config.d), Int(config.q), Int(config.m),
        Int(config.h), Int(config.base_id)))
    value.d > 0 && value.q > 0 && value.m > 0 && value.h > 0 &&
        0 <= value.base_id <= 3 || throw(ArgumentError("invalid robust configuration"))
    return value
end

"""Stable logical catalog key; all numerical inputs are separately content hashed."""
function robust_archive_key(config)
    c = _robust_config(config)
    return "robust-d$(c.d)-q$(c.q)-m$(c.m)-h$(c.h)-base$(c.base_id)"
end

function _robust_checked_relative(path::AbstractString)
    !isempty(path) && !isabspath(path) && !occursin(':', path) && !occursin('\\', path) ||
        throw(ArgumentError("robust archive paths must be relative forward-slash paths"))
    parts = split(path, '/')
    all(part -> !isempty(part) && part != "." && part != "..", parts) ||
        throw(ArgumentError("robust archive paths may not contain traversal components"))
    return String(path)
end

function _robust_archive_config(config)
    value = _robust_config(config)
    value.q != 1000 || throw(ArgumentError("robust q=1000 input archives are no longer supported"))
    return value
end

_robust_packaged_configurations(; base_id=0) =
    filter(c -> c.q in (20, 100), robust_configurations(; base_id))

"""A typed logical configuration, checked content identity, path, and start identities."""
struct RobustArchiveRecord
    configuration::RobustArchiveConfig
    instance_hash::String
    path::String
    start_hashes::Vector{String}

    function RobustArchiveRecord(configuration, identity, path, starts)
        config = _robust_archive_config(configuration)
        identity isa AbstractString && occursin(r"^[0-9a-f]{64}$", identity) ||
            throw(ArgumentError("invalid robust instance identity"))
        starts isa AbstractVector && all(x -> x isa AbstractString &&
            occursin(r"^[0-9a-f]{64}$", x), starts) ||
            throw(ArgumentError("invalid robust start identities"))
        relative = _robust_checked_relative(path)
        return new(config, String(identity), relative, String.(starts))
    end
end

_robust_package_root() = normpath(joinpath(@__DIR__, ".."))
_robust_index_path(root) = joinpath(root, "data", "robust", "index.json")

function _robust_record_json(record::RobustArchiveRecord)
    return Dict("key" => robust_archive_key(record.configuration),
        "configuration" => Dict(string(k) => v for (k, v) in pairs(record.configuration)),
        "instance_hash" => record.instance_hash, "path" => record.path,
        "start_hashes" => record.start_hashes, "artifact" => nothing)
end

function _read_robust_catalog(root)
    path = _robust_index_path(root)
    isfile(path) || throw(ArgumentError("missing robust catalog; restore data/robust/index.json from the repository"))
    catalog = JSON.parsefile(path)
    get(catalog, "format", nothing) == ROBUST_CATALOG_FORMAT &&
        get(catalog, "version", nothing) == 1 || throw(ArgumentError("unsupported robust catalog"))
    provenance = _validate_robust_provenance(get(catalog, "generation_provenance", nothing))
    payload = Dict("records" => catalog["records"], "bundles" => catalog["bundles"],
        "generation_provenance" => provenance)
    bytes2hex(sha256(_canonical_json(payload))) == catalog["sha256"] ||
        throw(ArgumentError("robust catalog checksum mismatch"))
    isempty(catalog["bundles"]) ||
        throw(ArgumentError("robust artifact bundles are no longer supported"))
    records = RobustArchiveRecord[]
    seen = Set{String}()
    for value in catalog["records"]
        raw = value["configuration"]
        config = (; block=Symbol(raw["block"]), d=raw["d"], q=raw["q"], m=raw["m"],
            h=raw["h"], base_id=raw["base_id"])
        value["artifact"] === nothing ||
            throw(ArgumentError("robust artifact archives are no longer supported"))
        record = RobustArchiveRecord(config, value["instance_hash"], value["path"],
            value["start_hashes"])
        key = robust_archive_key(config)
        value["key"] == key && !(key in seen) || throw(ArgumentError("duplicate or invalid robust catalog key"))
        push!(seen, key)
        push!(records, record)
    end
    return records, provenance
end

"""Read and validate the catalog; this never generates or downloads inputs."""
load_robust_catalog(; root=_robust_package_root()) = first(_read_robust_catalog(root))

function _robust_preparation_provenance(root, current)
    _validate_robust_provenance(current)
    isfile(_robust_index_path(root)) || return current
    _, recorded = _read_robust_catalog(root)
    # Preserve descriptive provenance in regenerated manifests.
    return _check_robust_generation_environment(recorded, current)
end

function _write_robust_json(path, value)
    mkpath(dirname(path))
    temporary, io = mktemp(dirname(path))
    try
        write(io, _canonical_json(value) * "\n")
        close(io)
        mv(temporary, path; force=true)
    finally
        isopen(io) && close(io)
        isfile(temporary) && rm(temporary)
    end
    return path
end

function _save_robust_catalog!(root, records;
                               provenance=_robust_generation_provenance())
    _validate_robust_provenance(provenance)
    combined = Dict(robust_archive_key(record.configuration) => record for record in records)
    length(combined) == length(records) || throw(ArgumentError("duplicate robust catalog keys"))
    if isfile(_robust_index_path(root))
        old_records, old_provenance = _read_robust_catalog(root)
        provenance = _check_robust_generation_environment(old_provenance, provenance)
        for record in old_records
            key = robust_archive_key(record.configuration)
            if haskey(combined, key)
                _canonical_json(_robust_record_json(combined[key])) ==
                    _canonical_json(_robust_record_json(record)) ||
                    throw(ArgumentError("refusing to replace a different robust catalog identity: $key"))
            else
                combined[key] = record
            end
        end
    end
    values = [_robust_record_json(combined[key]) for key in sort!(collect(keys(combined)))]
    # Keep the v1 envelope and record encoding used by the retained catalog.
    payload = Dict("records" => values, "bundles" => Dict{String,Any}(),
        "generation_provenance" => provenance)
    catalog = merge(Dict("format" => ROBUST_CATALOG_FORMAT, "version" => 1,
        "sha256" => bytes2hex(sha256(_canonical_json(payload)))), payload)
    return _write_robust_json(_robust_index_path(root), catalog)
end

"""Load a catalog input once, checking its instance, starts, and logical mapping."""
function load_robust_input(config; root=_robust_package_root())
    key = robust_archive_key(_robust_archive_config(config))
    records = load_robust_catalog(; root)
    index = findfirst(record -> robust_archive_key(record.configuration) == key, records)
    index === nothing && throw(ArgumentError("robust configuration is absent from the catalog: $key"))
    record = records[index]
    path = joinpath(root, record.path)
    isdir(path) || throw(ArgumentError("missing robust input archive: $(record.path)"))
    problem, starts = load_instance(abspath(path))
    instance_hash(problem) == record.instance_hash && start_hash.(starts) == record.start_hashes ||
        throw(ArgumentError("robust archive differs from catalog identities"))
    config = record.configuration
    problem.block == config.block && (problem.d, problem.q, problem.m) ==
        (config.d, config.q, config.m) && get(problem.metadata, "base_id", nothing) ==
        config.base_id && get(problem.metadata, "facet_factor", nothing) == config.h ||
        throw(ArgumentError("robust logical configuration differs from the archived problem"))
    return (; problem, starts, record, path=normpath(path))
end

"""Resolve and verify a catalog archive; callers needing data use `load_robust_input`."""
resolve_robust_archive(config; root=_robust_package_root()) = load_robust_input(config; root).path

"""
    prepare_robust_archives(; root, base_ids=0:3, io=stdout)

Explicit, human-run preparation of the q=20/100 archives and checked catalog.
Each completed base is recorded. Existing different content is rejected.
"""
function prepare_robust_archives(; root=_robust_package_root(), base_ids=0:3, io=stdout)
    _robust_preparation_runtime_guard()
    provenance = _robust_generation_provenance()
    ids = sort!(unique(Int.(collect(base_ids))))
    !isempty(ids) && all(id -> 0 <= id <= 3, ids) ||
        throw(ArgumentError("robust preparation base IDs must be a nonempty subset of 0:3"))
    root = abspath(root)
    provenance = _robust_preparation_provenance(root, provenance)
    mkpath(root)
    for base_id in ids
        records = RobustArchiveRecord[]
        for config in _robust_packaged_configurations(; base_id)
            println(io, "Preparing ", robust_archive_key(config))
            flush(io)
            problem = generate_instance(; config...)
            regenerations = Dict{String,Int}()
            starts = generate_starts(problem; count=5, regeneration_log=regenerations)
            identity = instance_hash(problem)
            relative = "data/robust/small/$identity"
            save_instance(joinpath(root, relative), problem, starts;
                start_regenerations=regenerations, generation_provenance=provenance)
            push!(records, RobustArchiveRecord(config, identity, relative, start_hash.(starts)))
        end
        _save_robust_catalog!(root, records; provenance)
    end
    records = load_robust_catalog(; root)
    println(io, "Recorded ", length(records), " robust configurations in ", _robust_index_path(root))
    return records
end
