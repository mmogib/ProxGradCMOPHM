# Compare Figures 1–5 and Tables 3–6 with the paper's artifact checksums.
include(joinpath(@__DIR__,"..","analysis","output_checks.jl"))
if abspath(PROGRAM_FILE)==abspath(@__FILE__)
    OutputChecks.main()
end
