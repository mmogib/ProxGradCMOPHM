# Verify the downloaded numerical database and SD reference assets.
include(joinpath(@__DIR__,"..","analysis","output_checks.jl"))
if abspath(PROGRAM_FILE)==abspath(@__FILE__)
    OutputChecks.assets_main()
end
