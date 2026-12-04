# Restore only the native Info CreationDate after ordinary CairoMakie.save,
# retaining Cairo's object order, compression and all rendered page contents.
const _PAPER_ZLIB=CairoMakie.Cairo.Cairo_jll.Zlib_jll.libz

function _paper_pdf_inflate(bytes)
    capacity=max(8192,8length(bytes))
    while capacity<=8*1024^2
        output=Vector{UInt8}(undef,capacity);used=Ref{Culong}(capacity)
        status=ccall((:uncompress,_PAPER_ZLIB),Cint,
            (Ptr{UInt8},Ref{Culong},Ptr{UInt8},Culong),output,used,bytes,length(bytes))
        status==0 && return output[1:Int(used[])]
        status== -5 || error("unexpected PDF compression status: $status")
        capacity*=2
    end
    error("unexpectedly large PDF metadata stream")
end

function _paper_pdf_deflate(bytes)
    bound=ccall((:compressBound,_PAPER_ZLIB),Culong,(Culong,),length(bytes))
    output=Vector{UInt8}(undef,Int(bound));used=Ref{Culong}(bound)
    status=ccall((:compress2,_PAPER_ZLIB),Cint,
        (Ptr{UInt8},Ref{Culong},Ptr{UInt8},Culong,Cint),output,used,bytes,length(bytes),-1)
    status==0 || error("could not compress PDF metadata: $status")
    output[1:Int(used[])]
end

function _paper_pdf_header(bytes,start)
    rest=String(copy(bytes[start+1:end]))
    boundary=findfirst("\nstream\n",rest)
    isnothing(boundary) && error("expected a Cairo PDF stream")
    String(Vector{UInt8}(codeunits(rest)[1:last(boundary)]))
end

function _paper_pdf_stream(bytes,start,finish,n)
    prefix=_paper_pdf_header(bytes,start);first=start+sizeof(prefix)+1
    first+n-1<=finish || error("invalid PDF stream length")
    (prefix=prefix,compressed=bytes[first:first+n-1],suffix=bytes[first+n:finish])
end

function _paper_pdf_number(header,name)
    field=match(Regex("/"*name*"\\s+(\\d+)"),header)
    isnothing(field) && error("missing Cairo PDF field: $name")
    parse(Int,field.captures[1])
end
_paper_pdf_field(header,name,value)=replace(header,Regex("/"*name*"\\s+\\d+")=>"/$name $value";count=1)

function _paper_pdf_integer(bytes,position,width)
    value=0
    for byte in bytes[position:position+width-1];value=(value<<8)|Int(byte);end
    value
end

function _paper_pdf_date(iso)
    fields=match(r"^(\d{4})-(\d{2})-(\d{2})T(\d{2}):(\d{2}):(\d{2})([+-])(\d{2}):(\d{2})$",iso)
    isnothing(fields) && error("publication date must have an explicit UTC offset")
    "D:"*join(fields.captures[1:6])*fields.captures[7]*fields.captures[8]*"'"*fields.captures[9]
end

"""Restore Cairo's native CreationDate spelling and its affected stream offsets."""
function _paper_normalize_creation_date!(path,date)
    occursin(r"^D:\d{14}(?:Z|[+-]\d{2}'\d{2})$",date) || error("unsupported native PDF date")
    bytes=read(path);text=String(copy(bytes))
    startswith(text,"%PDF-") || error("expected a PDF document")
    trailer=match(r"startxref\n(\d+)\n%%EOF\s*$"a,text)
    isnothing(trailer) && error("expected a Cairo PDF trailer")
    xref=parse(Int,trailer.captures[1]);header=_paper_pdf_header(bytes,xref)
    occursin("/Type /XRef",header) && !occursin(r"/(?:Prev|Index|Encrypt)\b",header) ||
        error("unsupported Cairo PDF cross-reference format")
    widthmatch=match(r"/W \[\s*(\d+)\s+(\d+)\s+(\d+)\s*\]",header)
    isnothing(widthmatch) && error("missing PDF cross-reference widths")
    widths=parse.(Int,widthmatch.captures);all(w->1<=w<=8,widths) || error("invalid PDF widths")
    size=_paper_pdf_number(header,"Size")
    xrefstream=_paper_pdf_stream(bytes,xref,length(bytes),_paper_pdf_number(header,"Length"))
    raw=_paper_pdf_inflate(xrefstream.compressed);stride=sum(widths)
    length(raw)==size*stride || error("unexpected PDF cross-reference size")
    entries=[[_paper_pdf_integer(raw,i*stride+1+sum(widths[1:j-1]),widths[j])
        for j in 1:3] for i in 0:size-1]
    info=_paper_pdf_number(header,"Info")
    entries[info+1][1]==2 || error("expected compressed PDF Info metadata")
    streamid=entries[info+1][2];entries[streamid+1][1]==1 || error("invalid PDF Info stream")
    start=entries[streamid+1][2];streamheader=_paper_pdf_header(bytes,start)
    occursin("/Type /ObjStm",streamheader) && occursin("/Filter /FlateDecode",streamheader) ||
        error("unsupported PDF Info compression")
    lengthref=match(r"/Length (\d+) 0 R",streamheader)
    isnothing(lengthref) && error("expected Cairo's indirect metadata length")
    lengthid=parse(Int,lengthref.captures[1]);entries[lengthid+1][1]==1 || error("invalid metadata length object")
    lengthstart=entries[lengthid+1][2]
    physical=sort!([entry[2] for entry in entries if entry[1]==1])
    finish(position)=begin
        index=findfirst(==(position),physical)
        isnothing(index) && error("missing physical PDF object")
        index<length(physical) ? physical[index+1] : length(bytes)
    end
    lengthfinish=finish(lengthstart)
    lengthobject=String(bytes[lengthstart+1:lengthfinish])
    number=match(r"^(\d+ 0 obj\s+)\d+(\s+endobj\s*)$",lengthobject)
    isnothing(number) && error("unsupported metadata length object")
    oldlength=parse(Int,match(r"\s(\d+)\s+endobj",lengthobject).captures[1])
    streamfinish=finish(start)
    stream=_paper_pdf_stream(bytes,start,streamfinish,oldlength)
    decoded=_paper_pdf_inflate(stream.compressed)
    bodyfirst=_paper_pdf_number(streamheader,"First");nobjects=_paper_pdf_number(streamheader,"N")
    indices=parse.(Int,split(String(decoded[1:bodyfirst])))
    length(indices)==2nobjects || error("invalid compressed PDF object directory")
    identifiers=indices[1:2:end];offsets=indices[2:2:end]
    offsets==sort(offsets) && first(offsets)==0 || error("invalid compressed PDF object offsets")
    infoindex=entries[info+1][3]+1
    identifiers[infoindex]==info || error("PDF Info index differs from its object directory")
    chunks=[decoded[bodyfirst+offsets[i]+1:bodyfirst+(i<nobjects ? offsets[i+1] : length(decoded)-bodyfirst)] for i in 1:nobjects]
    original=String(chunks[infoindex])
    length(collect(eachmatch(r"/CreationDate \([^)]*\)",original)))==1 || error("missing unique PDF CreationDate")
    chunks[infoindex]=Vector{UInt8}(codeunits(replace(original,r"/CreationDate \([^)]*\)"=>"/CreationDate ($date)";count=1)))
    directory=IOBuffer();offset=0
    for (identifier,chunk) in zip(identifiers,chunks)
        println(directory,identifier," ",offset);offset+=length(chunk)
    end
    directorybytes=take!(directory)
    compressed=_paper_pdf_deflate(vcat(directorybytes,chunks...))
    prefix=_paper_pdf_field(stream.prefix,"First",length(directorybytes))
    streambytes=vcat(Vector{UInt8}(codeunits(prefix)),compressed,stream.suffix)
    lengthbytes=Vector{UInt8}(codeunits(number.captures[1]*string(length(compressed))*number.captures[2]))
    patches=sort!([(start,streamfinish,streambytes),(lengthstart,lengthfinish,lengthbytes)];by=first)
    all(p->p[2]<=xref,patches) || error("metadata overlaps the PDF trailer")
    body=UInt8[];cursor=0
    for (a,b,replacement) in patches
        a>=cursor || error("overlapping PDF metadata objects")
        append!(body,bytes[cursor+1:a]);append!(body,replacement);cursor=b
    end
    append!(body,bytes[cursor+1:xref]);newxref=length(body)
    for entry in entries
        entry[1]==1 || continue
        entry[2]+=sum((length(p[3])-(p[2]-p[1]) for p in patches if entry[2]>=p[2]);init=0)
    end
    newwidths=[max(1,cld(ndigits(maximum(entry[j] for entry in entries);base=2),8)) for j in 1:3]
    encoded=UInt8[]
    for entry in entries,j in 1:3,shift in reverse(0:newwidths[j]-1)
        push!(encoded,UInt8((entry[j]>>(8shift))&0xff))
    end
    compressedxref=_paper_pdf_deflate(encoded)
    xrefprefix=_paper_pdf_field(xrefstream.prefix,"Length",length(compressedxref))
    xrefprefix=replace(xrefprefix,r"/W \[\s*\d+\s+\d+\s+\d+\s*\]"=>"/W ["*join(newwidths," ")*"]";count=1)
    suffix=replace(String(xrefstream.suffix),r"startxref\n\d+"=>"startxref\n$newxref";count=1)
    write(path,vcat(body,Vector{UInt8}(codeunits(xrefprefix)),compressedxref,Vector{UInt8}(codeunits(suffix))))
    path
end

function _paper_save_pdf(path,figure,artifact;pt_per_unit=.75)
    expected=PAPER_PUBLICATION_METADATA["cairo_version"]
    version=unsafe_string(ccall((:cairo_version_string,CairoMakie.Cairo.libcairo),Cstring,()))
    version==expected || error("Paper PDFs require cairo $expected; loaded $version. Instantiate analysis/report.")
    date=PAPER_PUBLICATION_METADATA["artifacts"][artifact]["creation_date"]
    try
        save(path,figure;pt_per_unit)
        _paper_normalize_creation_date!(path,_paper_pdf_date(date))
    catch
        isfile(path) && rm(path;force=true)
        rethrow()
    end
    path
end
