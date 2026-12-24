# Paper Tables 2–3 and Figures 1–2; Supplementary Material Tables S2–S3 and
# Figures S1–S3, evaluated from stored observations only.
const PAPER_OUTPUT_FILES=("F1_profiles.pdf","F2_variant_profiles.pdf","F3_rates.pdf",
    "F4_paths.pdf","F5_fronts.pdf","T2_success.tex","T3_savings.tex",
    "T4_initialization.tex","T5_fronts.tex")
const PAPER_PUBLICATION_METADATA=JSON.parsefile(joinpath(@__DIR__,"..","data","publication","artifacts.json"))

"""Select the complete fixed-(N0) history and stored C¹ history for Supplementary Material Figure S2."""
function paper_rate_curves(traces)
    selected=Dict{String,Any}[]
    main=filter(r->r["block"]=="main" && r["setting"]=="explicit_n0_fixed",traces)
    candidates=Dict{String,Any}[]
    for id in unique(r["run_id"] for r in main)
        rows=filter(r->r["run_id"]==id,main)
        maximum(r["k"] for r in rows)>=20 || continue
        any(r->r["status"]=="terminal",rows) || continue
        append!(candidates,paper_rates(rows))
    end
    isempty(candidates) && throw(ArgumentError("no complete fixed N0 history with at least 20 updates"))
    sort!(candidates;by=c->(last(c["k"]),c["instance_key"],c["start_id"],c["run_id"]))
    push!(selected,first(candidates))
    append!(selected,filter(c->c["block"]=="c1",paper_rates(traces)))
    length(selected)==2 || throw(ArgumentError("the stored C¹ rate history is missing"))
    selected
end

function paper_support_additions(rows,inventory)
    selected=filter(r->r["problem"]=="P2" && r["block"]=="robust" && r["initialization"]=="G0",rows)
    catalog=filter(r->r["problem"]=="P2" && r["block"]=="robust",inventory)
    savings=paper_statistics(selected;inventory=catalog)["savings"]
    mechanisms=paper_mechanisms(selected;inventory=catalog)
    for r in [savings;mechanisms];r["group"]="P2 support function";end
    (;savings,mechanisms,support=paper_support_comparisons(rows;inventory))
end

_paper_digest_file(path)=bytes2hex(open(SHA.sha256,path))
function _paper_canonical(x)
    x isa AbstractDict && return "{"*join([JSON.json(string(k))*":"*_paper_canonical(x[k])
        for k in sort!(collect(keys(x));by=string)],",")*"}"
    x isa Union{AbstractVector,Tuple} && return "["*join(_paper_canonical.(collect(x)),",")*"]"
    JSON.json(x)
end

"""Authenticate the certified SD curve against the stored instance and endpoints."""
function paper_reference_front(db,path)
    front=JSON.parsefile(path)
    required=("points","source_instance","source_inventory_sha256","max_certificate_gap",
        "max_certificate_gap_exact","front_count","max_successive_gaps","excess_by_method")
    all(k->haskey(front,k),required) || throw(ArgumentError("incomplete certified reference front"))
    get(front,"complete",false) && get(front,"schema_version",nothing)==1 ||
        throw(ArgumentError("reference front is incomplete or has an unsupported version"))
    row=query_one(db,"SELECT instance_id,instance_key,data FROM instances WHERE problem='P1' AND block='sd'")
    row===nothing && throw(ArgumentError("source SD instance is missing"))
    identity=front["source_instance"]
    identity["instance_key"]==row["instance_key"] &&
        identity["data_sha256"]==bytes2hex(SHA.sha256(Vector{UInt8}(row["data"]))) ||
        throw(ArgumentError("reference front belongs to a different stored SD instance"))
    source=query_rows(db,"""SELECT r.run_id,r.status,r.final_x_json,t.setting_key,t.method AS stored_method
        FROM runs r JOIN settings t USING(setting_id)
        WHERE r.instance_id=? AND r.status='success' ORDER BY r.run_id""",(row["instance_id"],))
    snapshot(x)=let q=Rational{BigInt}(exact_number(x))
        Dict("numerator"=>string(numerator(q)),"denominator"=>string(denominator(q)))
    end
    inventory=[Dict("run_id"=>r["run_id"],"status"=>r["status"],"setting_key"=>r["setting_key"],
        "stored_method"=>r["stored_method"],"point"=>snapshot.(JSON.parse(r["final_x_json"]))) for r in source]
    front["source_inventory_sha256"]==bytes2hex(SHA.sha256(_paper_canonical(inventory))) ||
        throw(ArgumentError("reference front endpoint inventory differs from the report source"))
    0<=exact_number(front["max_certificate_gap_exact"])<=1//10^7 ||
        throw(ArgumentError("reference front certificate gap exceeds the required tolerance"))
    points=front["points"]
    length(points)==front["front_count"] && length(points)>=2 &&
        all(p->length(p)==2 && all(isfinite,p),points) || throw(ArgumentError("invalid reference curve"))
    front
end

"""Validate destinations before creating files; reject aliases of either source input."""
function validate_paper_paths(dbpath,output,front)
    isfile(dbpath) || throw(ArgumentError("database does not exist: $dbpath"))
    isfile(front) || throw(ArgumentError("reference front does not exist: $front"))
    ispath(output) && !isdir(output) && throw(ArgumentError("output must be a directory"))
    for name in PAPER_OUTPUT_FILES
        destination=joinpath(output,name)
        ispath(destination) && !isfile(destination) && throw(ArgumentError("output must be a file: $name"))
        for input in (dbpath,front)
            abspath(destination)!=abspath(input) && !(ispath(destination) && samefile(destination,input)) ||
                throw(ArgumentError("publication output aliases an input: $name"))
        end
        if ispath(destination)
            any(other->other!=name && isfile(joinpath(output,other)) &&
                samefile(destination,joinpath(output,other)),readdir(output)) &&
                throw(ArgumentError("publication output aliases another file: $name"))
        end
    end
    nothing
end

"""Write the paper's four tables and five figures from a read-only database snapshot."""
function write_paper(dbpath;output,front,io=stdout)
    dbpath=abspath(dbpath);output=abspath(output);front=abspath(front)
    validate_paper_paths(dbpath,output,front)
    source_sha=_paper_digest_file(dbpath);front_sha=_paper_digest_file(front)
    previous=isdir(output) ? Dict(name=>_paper_digest_file(joinpath(output,name)) for name in readdir(output)
        if isfile(joinpath(output,name)) && !(name in PAPER_OUTPUT_FILES)) : Dict{String,String}()
    db=readonly_db(dbpath)
    data,reference=try
        SQLite.execute(db,"BEGIN")
        (paper_data(db),paper_reference_front(db,front))
    finally
        DBInterface.close!(db)
    end
    rows=data["runs"];inventory=data["inventory"]
    isempty(rows) && throw(ArgumentError("no Problems 1–4 observations in the database"))
    stats=paper_statistics(rows;inventory);profiles=paper_presentation_profiles(rows;inventory)
    fronts=paper_fronts(rows)
    for (block,values) in paper_front_hypervolumes(fronts), (setting,item) in values["settings"]
        fronts[block]["settings"][setting]["hypervolume"]=item["value"]
    end
    rates=paper_rate_curves(data["traces"])
    additions=paper_support_additions(rows,inventory)
    mechanisms=[paper_mechanisms(rows;inventory);additions.mechanisms]
    initializations=paper_initializations(inventory,rows)
    figures=Dict{String,Any}()
    mkpath(output)
    mktempdir(dirname(output)) do scratch
        figures["F1"]=_paper_profiles_figure(joinpath(scratch,PAPER_OUTPUT_FILES[1]),
            profiles["comparison_profiles"],PAPER_ALL_SETTINGS)
        figures["F2"]=_paper_profiles_figure(joinpath(scratch,PAPER_OUTPUT_FILES[2]),
            profiles["variant_profiles"],PAPER_OURS;variants=true)
        figures["F3"]=_paper_rates_figure(joinpath(scratch,PAPER_OUTPUT_FILES[3]),rates)
        figures["F4"]=_paper_paths_figure(joinpath(scratch,PAPER_OUTPUT_FILES[4]),data["paths"])
        figures["F5"]=_paper_front_figure(joinpath(scratch,PAPER_OUTPUT_FILES[5]),fronts;reference_front=reference)
        for (name,writer,items) in (("T2_success.tex",_paper_success_table,stats["outcomes"]),
                ("T3_savings.tex",(out,items)->_paper_savings_table(out,items,mechanisms;
                    support=additions.support,support_savings=additions.savings),stats["savings"]),
                ("T4_initialization.tex",_paper_initial_table,initializations),
                ("T5_fronts.tex",_paper_front_table,fronts))
            open(out->writer(out,items),joinpath(scratch,name),"w")
        end
        _paper_digest_file(dbpath)==source_sha || error("source database changed during publication reporting")
        _paper_digest_file(front)==front_sha || error("reference front changed during publication reporting")
        all(name->_paper_digest_file(joinpath(output,name))==previous[name],keys(previous)) ||
            error("an unrelated output file changed during publication reporting")
        validate_paper_paths(dbpath,output,front)
        for name in PAPER_OUTPUT_FILES;cp(joinpath(scratch,name),joinpath(output,name);force=true);end
    end
    result=Dict("output_hashes"=>Dict(name=>_paper_digest_file(joinpath(output,name)) for name in PAPER_OUTPUT_FILES),
        "source_database_sha256"=>source_sha,"reference_front_sha256"=>front_sha,
        "figures"=>figures,"rates"=>rates)
    println(io,"Wrote paper Tables 2–3 and Figures 1–2, Supplementary Material Tables S2–S3 and Figures S1–S3 to ",output)
    for name in PAPER_OUTPUT_FILES
        println(io,result["output_hashes"][name],"  ",name)
    end
    result
end
