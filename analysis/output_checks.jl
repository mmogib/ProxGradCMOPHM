module OutputChecks
using SHA, JSON

"""Compare generated artifacts with the recorded checksums for the paper and Supplementary Material."""
function check_outputs(directory, artifacts)
    result=Dict{String,NamedTuple}()
    for (name,metadata) in artifacts
        basename(name)==name && name ∉ (".","..") ||
            throw(ArgumentError("artifact name must be a filename: $name"))
        expected=lowercase(String(metadata["sha256"]))
        occursin(r"^[0-9a-f]{64}$",expected) ||
            throw(ArgumentError("invalid SHA-256 for $name"))
        file=joinpath(directory,name)
        actual=isfile(file) ? open(io->bytes2hex(sha256(io)),file) : nothing
        result[name]=(expected=expected,actual=actual,matches=actual==expected)
    end
    result
end

"""Check every downloaded file listed in the release's SHA256SUMS manifest."""
function check_assets(directory)
    artifacts=Dict{String,Any}()
    for line in readlines(joinpath(directory,"SHA256SUMS"))
        isempty(strip(line)) && continue
        entry=match(r"^([0-9a-fA-F]{64})  (.+)$",line)
        entry===nothing && throw(ArgumentError("invalid SHA256SUMS line"))
        name=String(entry.captures[2])
        haskey(artifacts,name) && throw(ArgumentError("duplicate asset: $name"))
        artifacts[name]=Dict("sha256"=>String(entry.captures[1]))
    end
    isempty(artifacts) && throw(ArgumentError("SHA256SUMS is empty"))
    check_outputs(directory,artifacts)
end

function assets_main(args=ARGS)
    length(args)==1 && startswith(only(args),"--directory=") ||
        throw(ArgumentError("Usage: julia --project=. scripts/check_assets.jl --directory=results"))
    directory=split(only(args),'=';limit=2)[2]
    isempty(directory) && throw(ArgumentError("--directory requires a directory"))
    result=check_assets(directory)
    for name in sort!(collect(keys(result)))
        row=result[name]
        println(row.matches ? "PASS " : "FAIL ",name," ",something(row.actual,"missing"))
    end
    all(row.matches for row in values(result)) || error("Release assets failed SHA-256 verification")
    result
end

function main(args=ARGS)
    length(args)==1 && startswith(only(args),"--output=") ||
        throw(ArgumentError("Usage: julia --project=. scripts/check_outputs.jl --output=results/paper"))
    directory=split(only(args),'=';limit=2)[2]
    isempty(directory) && throw(ArgumentError("--output requires a directory"))
    metadata=JSON.parsefile(joinpath(@__DIR__,"..","data","publication","artifacts.json"))
    result=check_outputs(directory,metadata["artifacts"])
    for name in sort!(collect(keys(result)))
        row=result[name]
        println(row.matches ? "PASS " : "FAIL ",name," ",something(row.actual,"missing"))
    end
    all(row.matches for row in values(result)) ||
        error("Generated artifacts differ from the paper or Supplementary Material; see the checksums above")
    println("All ",length(result)," artifacts match the paper and Supplementary Material byte for byte.")
    result
end
end
