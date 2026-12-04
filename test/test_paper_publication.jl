using Test
import SQLite, JSON, DBInterface, SHA

@testset "Standalone publication interface" begin
    @test isdefined(NumericsResults,:write_paper)
    @test isdefined(NumericsResults,:validate_paper_paths)
    @test isdefined(NumericsResults,:PAPER_OUTPUT_FILES)
end

function publication_fixture(dir)
    NR=NumericsResults
    digest(bytes)=bytes2hex(SHA.sha256(bytes))
    exact(n,d=1)=Dict("numerator"=>string(n),"denominator"=>string(d))
    database=joinpath(dir,"source.sqlite")
    source_blob=Vector{UInt8}(codeunits("bounded publication fixture"))
    endpoints=[[exact(1,3),exact(2,3)],[exact(2,3),exact(1,3)]]
    db=NR.open_results(database)
    try
        for (id,problem,key,block) in ((1,"P1","sd-fixture","sd"),
                (2,"P2","main-fixture","main"),(3,"P2","c1-fixture","c1"),
                (4,"P3","paths-fixture","two_minimizer"))
            SQLite.execute(db,"INSERT INTO instances VALUES (?,?,?,?,?,?)",
                (id,problem,key,block,JSON.json(Dict("d"=>2,"q"=>20,"m"=>2,"n"=>2)),
                    id==1 ? source_blob : nothing))
        end
        for (id,instance,start) in ((1,1,1),(2,1,2),(3,2,1),(4,3,1),(5,4,1))
            SQLite.execute(db,"INSERT INTO starts VALUES (?,?,?,?,NULL)",(id,instance,string(start),start))
        end
        SQLite.execute(db,"INSERT INTO sessions VALUES ('fixture','test','{}',NULL,NULL)")
        SQLite.execute(db,"INSERT INTO settings VALUES (1,'explicit_n3_spectral','core','N3','spectral','G0','{}','{}')")
        SQLite.execute(db,"INSERT INTO settings VALUES (2,'explicit_n0_fixed','core','N0','fixed','G0','{}','{}')")
        function run(id,instance,start,setting,iterations;objectives=nothing,point=nothing)
            SQLite.execute(db,"""INSERT INTO runs(run_id,instance_id,start_id,setting_id,session_id,
                status,iterations,model_solves,primary_seconds,inclusive_seconds,counters_json,
                times_json,caps_json,final_f_json,final_x_json)
                VALUES (?,?,?,?,'fixture','success',?,?,1,1.1,
                    '{"g_evals":3,"g_evals_rejected_trials":0,"rejected_trials":1}','{}','{}',?,?)""",
                (id,instance,start,setting,iterations,iterations+1,
                    isnothing(objectives) ? nothing : JSON.json(objectives),
                    isnothing(point) ? nothing : JSON.json(point)))
        end
        run(1,1,1,1,2;objectives=[0.,4.],point=endpoints[1])
        run(2,1,2,1,2;objectives=[2.,1.],point=endpoints[2])
        for (id,instance,start,updates) in ((3,2,3,23),(4,3,4,8))
            run(id,instance,start,2,updates)
            for k in 0:updates
                value=1/(k+1)
                SQLite.execute(db,"INSERT INTO traces VALUES (?,?,?,1,0,?,0,?,'fixture',0,?,NULL,?)",
                    (id,k,k,value,value,k==updates ? nothing : sqrt(value),
                        k==updates ? "terminal" : "accepted"))
            end
        end
        SQLite.execute(db,"CREATE TABLE paths(run_id INTEGER REFERENCES runs,k INTEGER,point_json TEXT,PRIMARY KEY(run_id,k))")
        for (side_index,side) in enumerate(("negative","positive")),control in 0:3
            setting_id=3+4(side_index-1)+control;run_id=setting_id+2
            SQLite.execute(db,"INSERT INTO settings VALUES (?,?,'core',?,'fixed','G0',?,'{}')",
                (setting_id,"explicit_n$(control)_fixed_selection_$side","N$control",
                    JSON.json(Dict("selection"=>side))))
            run(run_id,4,5,setting_id,1)
            for (k,point) in ((0,[exact(0),exact(0)]),(1,[exact(1),exact(side=="negative" ? -1 : 1)]))
                SQLite.execute(db,"INSERT INTO paths VALUES (?,?,?)",(run_id,k,JSON.json(point)))
            end
        end
        # Released observations are checkpointed, standalone SQLite snapshots.
        SQLite.execute(db,"PRAGMA journal_mode=DELETE")
    finally
        DBInterface.close!(db)
    end
    inventory=[Dict("run_id"=>id,"status"=>"success","setting_key"=>"explicit_n3_spectral",
        "stored_method"=>"core","point"=>endpoints[id]) for id in 1:2]
    front=joinpath(dir,"front.json")
    write(front,JSON.json(Dict("schema_version"=>1,"complete"=>true,"front_count"=>3,
        "points"=>[[0.,4.],[1.,2.],[2.,1.]],
        "source_instance"=>Dict("instance_key"=>"sd-fixture","data_sha256"=>digest(source_blob)),
        "source_inventory_sha256"=>digest(NR._paper_canonical(inventory)),
        "max_certificate_gap"=>1e-8,"max_certificate_gap_exact"=>exact(1,100_000_000),
        "max_successive_gaps"=>[1.,2.],"excess_by_method"=>Dict())))
    (;database,front)
end

# Inspect the serialized Info dictionary, including Cairo's compressed objects.
function publication_pdf_info(path)
    pdf=read(path,String)
    objects=String[]
    for entry in eachmatch(r"/Type /ObjStm.*?stream\r?\n(.*?)\r?\nendstream"sa,pdf)
        compressed=Vector{UInt8}(codeunits(entry.captures[1]))
        buffer=Vector{UInt8}(undef,65536);used=Ref{Culong}(length(buffer))
        status=ccall((:uncompress,NumericsResults.CairoMakie.Cairo.Cairo_jll.Zlib_jll.libz),Cint,
            (Ptr{UInt8},Ref{Culong},Ptr{UInt8},Culong),buffer,used,compressed,length(compressed))
        status==0 || error("could not inspect the PDF object stream")
        push!(objects,String(buffer[1:Int(used[])]))
    end
    content=join(objects,"\n")
    producer=match(r"/Producer \((.*?)\)\s*\n",content)
    date=match(r"/CreationDate \((.*?)\)",content)
    @test producer!==nothing && date!==nothing
    @test !occursin(r"/ID\s*\["a,pdf)
    (producer=producer.captures[1],date=date.captures[1])
end

if isdefined(NumericsResults,:write_paper)
    @testset "Metadata normalization equals ordinary CairoMakie output byte for byte" begin
        if get(ENV,"PROXGRAD_TEST_REPORT_PLOTS","0")=="1"
            NR=NumericsResults
            isdefined(NR,:_paper_save_pdf) || Base.include(NR,joinpath(@__DIR__,"..","analysis","paper_plots.jl"))
            mktempdir() do dir
                function fresh_figure()
                    figure=Base.invokelatest(NR.Figure;size=(300,240))
                    axis=Base.invokelatest(NR.Axis,figure[1,1];xlabel="x",ylabel="y")
                    Base.invokelatest(NR.lines!,axis,[0.,1.,2.],[2.,0.,1.])
                    figure
                end
                native=joinpath(dir,"native.pdf");normalized=joinpath(dir,"normalized.pdf")
                Base.invokelatest(NR.save,native,fresh_figure();pt_per_unit=.75)
                info=publication_pdf_info(native)
                cp(native,normalized)
                Base.invokelatest(NR._paper_normalize_creation_date!,normalized,info.date)
                @test read(normalized)==read(native)
                sleep(1)
                Base.invokelatest(NR.save,normalized,fresh_figure();pt_per_unit=.75)
                @test publication_pdf_info(normalized).date!=info.date
                Base.invokelatest(NR._paper_normalize_creation_date!,normalized,info.date)
                if read(normalized)!=read(native)
                    retained=get(ENV,"PROXGRAD_TEST_PDF_PROOF_OUTPUT","")
                    if !isempty(retained)
                        mkpath(retained)
                        cp(native,joinpath(retained,"native.pdf");force=true)
                        cp(normalized,joinpath(retained,"normalized.pdf");force=true)
                    end
                end
                @test read(normalized)==read(native)
                before=read(normalized)
                Base.invokelatest(NR._paper_normalize_creation_date!,normalized,info.date)
                @test read(normalized)==before
                # A UTC date changes object offsets and exercises directory rebuilding.
                Base.invokelatest(NR._paper_normalize_creation_date!,normalized,"D:20000101000000Z")
                @test publication_pdf_info(normalized).date=="D:20000101000000Z"
                Base.invokelatest(NR._paper_normalize_creation_date!,normalized,info.date)
                @test read(normalized)==read(native)
            end
        end
    end

    @testset "Publication output cannot overwrite source inputs" begin
        mktempdir() do dir
            database=joinpath(dir,"source.sqlite");write(database,"database bytes")
            front=joinpath(dir,"front.json");write(front,"reference bytes")
            output=joinpath(dir,"paper");mkpath(output)
            hardlink(database,joinpath(output,"T2_success.tex"))
            @test_throws ArgumentError NumericsResults.validate_paper_paths(database,output,front)
            @test read(database,String)=="database bytes"
            rm(joinpath(output,"T2_success.tex"))
            hardlink(front,joinpath(output,"F5_fronts.pdf"))
            @test_throws ArgumentError NumericsResults.validate_paper_paths(database,output,front)
            @test read(front,String)=="reference bytes"
        end
    end

    @testset "Nine publication artifacts from a new directory and read-only inputs" begin
        if get(ENV,"PROXGRAD_TEST_REPORT_PLOTS","0")=="1"
            NR=NumericsResults
            isdefined(NR,:_paper_save_pdf) || Base.include(NR,joinpath(@__DIR__,"..","analysis","paper_plots.jl"))
            digest(path)=bytes2hex(open(SHA.sha256,path))
            mktempdir() do dir
                (;database,front)=publication_fixture(dir)
                source_before=read(database);front_before=read(front)
                output=joinpath(dir,"paper")
                @test !ispath(output)
                report=Base.invokelatest(NR.write_paper,database;output,front,io=devnull)
                expected=["F1_profiles.pdf","F2_variant_profiles.pdf","F3_rates.pdf","F4_paths.pdf",
                    "F5_fronts.pdf","T2_success.tex","T3_savings.tex","T4_initialization.tex","T5_fronts.tex"]
                @test sort(readdir(output))==expected
                @test report["output_hashes"]==Dict(name=>digest(joinpath(output,name)) for name in expected)
                @test read(database)==source_before && read(front)==front_before
                @test last(report["rates"][1]["k"])==23
                @test report["figures"]["F4"]["path_legend_labels"]==[raw"First direction $v^-$",raw"First direction $v^+$"]
                @test report["figures"]["F5"]["reference_points"]==3
                @test occursin("Full-objective acceptance",read(joinpath(output,"T3_savings.tex"),String))
                @test occursin(raw"\multicolumn{2}{c}{Time}",read(joinpath(output,"T3_savings.tex"),String))
                first_bytes=Dict(name=>read(joinpath(output,name)) for name in expected)
                for (name,time) in zip(expected[1:5],("093042","093045","093051","095821","093055"))
                    info=publication_pdf_info(joinpath(output,name))
                    @test info.producer=="cairo 1.18.6 (https://cairographics.org)"
                    @test info.date=="D:20261127$(time)+03'00"
                end
                write(joinpath(output,"reader-note.txt"),"retained\n")
                second=Base.invokelatest(NR.write_paper,database;output,front,io=devnull)
                @test all(name->read(joinpath(output,name))==first_bytes[name],expected)
                @test second["output_hashes"]==report["output_hashes"]
                retained=get(ENV,"PROXGRAD_TEST_PUBLICATION_OUTPUT","")
                if !isempty(retained)
                    mkpath(retained)
                    for name in expected
                        target=joinpath(retained,name)
                        if isfile(target)
                            @test read(target)==read(joinpath(output,name))
                        else
                            cp(joinpath(output,name),target)
                        end
                    end
                end
                @test read(joinpath(output,"reader-note.txt"),String)=="retained\n"
                @test read(database)==source_before && read(front)==front_before
                db=NR.readonly_db(database)
                try
                    @test SQLite.C.sqlite3_db_readonly(db.handle,"main")==1
                    @test NR.query_one(db,"PRAGMA journal_mode")["journal_mode"]=="delete"
                    @test_throws SQLite.SQLiteException SQLite.execute(db,"DELETE FROM traces")
                finally
                    DBInterface.close!(db)
                end
                @test sort(readdir(dir))==["front.json","paper","source.sqlite"]
            end
        end
    end
end

@testset "Publication command accepts only the three documented inputs" begin
    command=Module(gensym(:PublicationCommand))
    Core.eval(command,:(include(path)=Base.include(@__MODULE__,path)))
    Base.include(command,joinpath(@__DIR__,"..","scripts","reproduce_paper.jl"))
    @test Base.invokelatest(getfield(command,:main),["--help"])===nothing
    @test_throws ArgumentError Base.invokelatest(getfield(command,:main),
        ["--database=source.sqlite","--output=paper"])
    @test_throws ArgumentError Base.invokelatest(getfield(command,:main),
        ["--database=source.sqlite","--front=front.json","--output=paper","--unexpected=1"])
end
