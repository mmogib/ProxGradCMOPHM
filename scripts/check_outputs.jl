# Compare the paper and Supplementary Material artifacts with their recorded checksums.
include(joinpath(@__DIR__,"..","analysis","output_checks.jl"))
if abspath(PROGRAM_FILE)==abspath(@__FILE__)
    OutputChecks.main()
end
