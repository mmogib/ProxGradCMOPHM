"""Small explicit key/value CLI; no numerical execution modes."""
function results_args(args,required;flags=())
    options=Dict{String,String}()
    i=1
    while i<=length(args)
        arg=args[i]
        arg=="--help" && return nothing
        startswith(arg,"--") || throw(ArgumentError("expected --option=value, got $arg"))
        if arg[3:end] in flags
            options[arg[3:end]]="true"
            i+=1
            continue
        end
        if occursin('=',arg)
            key,value=split(arg[3:end],'=';limit=2)
        else
            key=arg[3:end];i+=1
            i<=length(args) || throw(ArgumentError("missing value for --$key"))
            value=args[i]
        end
        key in required || throw(ArgumentError("unknown option --$key"))
        haskey(options,key) && throw(ArgumentError("duplicate option --$key"))
        isempty(value) && throw(ArgumentError("empty --$key"))
        options[key]=value
        i+=1
    end
    for key in required
        haskey(options,key) || throw(ArgumentError("required option --$key"))
    end
    options
end
