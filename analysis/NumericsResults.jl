module NumericsResults
using SQLite, DBInterface, JSON, Dates, Statistics, Printf, SHA
include(joinpath(@__DIR__,"..","src","io_utils.jl"))
for filename in ("results_store.jl","results_export.jl","results_report.jl","results_cli.jl","paper_report.jl")
    include(filename)
end
include("paper_labels.jl")
# Pure reporting extensions remain usable without loading the plotting backend.
for filename in ("paper_presentation_data.jl","paper_tables.jl")
    include(filename)
end
include("paper_publication.jl")
end
