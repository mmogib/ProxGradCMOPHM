# Paper Figures 1–2 and Tables 2–3; Supplementary Material Figures S1–S3 and
# Tables S2–S3 from the released numerical observations.
include(joinpath(@__DIR__,"..","analysis","NumericsResults.jl"))
using .NumericsResults

function main(args=ARGS)
    options=NumericsResults.results_args(args,("database","front","output"))
    if options===nothing
        println("Usage: julia --threads=1 --project=analysis/report scripts/reproduce_paper.jl --database=results/numerics.sqlite --front=results/front.json --output=results/paper")
        return nothing
    end
    Base.include(NumericsResults,joinpath(@__DIR__,"..","analysis","paper_plots.jl"))
    Base.invokelatest(NumericsResults.write_paper,options["database"];
        output=options["output"],front=options["front"])
end

if abspath(PROGRAM_FILE)==abspath(@__FILE__)
    main()
end
