# Test suite for ProxGradCMOPHM
#
# Run: julia --project=. test/runtests.jl

# Standalone reporting consumes SQLite observations without loading numerical solvers.
if get(ENV,"PROXGRAD_TEST_GROUP","") in ("paper_standalone","paper_publication",
        "paper_presentation","paper_presentation_data","paper_presentation_tables",
        "paper_figures","paper_savings_extension","paper_rate_data","output_checks")
    using Test
    import DBInterface
    include(joinpath(@__DIR__,"..","analysis","NumericsResults.jl"))
    group=ENV["PROXGRAD_TEST_GROUP"]
    if group=="paper_standalone"
        include("test_paper_report.jl")
        include("test_p2_initialization_report.jl")
        include("test_paper_spd_sqpgs.jl")
    end
    group in ("paper_standalone","paper_presentation") && include("test_paper_presentation.jl")
    for (specific,file) in (("paper_presentation_data","test_paper_presentation_data.jl"),
            ("paper_presentation_tables","test_paper_presentation_tables.jl"),
            ("paper_figures","test_paper_figures.jl"),
            ("paper_savings_extension","test_paper_savings_extension.jl"),
            ("paper_rate_data","test_paper_rate_data.jl"),
            ("paper_publication","test_paper_publication.jl"))
        group in ("paper_standalone",specific) && include(file)
    end
    if group=="output_checks"
        include("test_output_checks.jl")
    end
    exit()
end

if get(ENV, "PROXGRAD_TEST_SETUP", "0") == "1"
    import Pkg
    Pkg.offline(get(ENV, "PROXGRAD_TEST_OFFLINE", "1") == "1")
    Pkg.resolve()
    Pkg.instantiate(; allow_autoprecomp=false)
end

push!(LOAD_PATH, joinpath(@__DIR__, "..", "src"))
using ProxGradCMOPHM
using Test, LinearAlgebra
import DBInterface
const TEST_GROUP = get(ENV, "PROXGRAD_TEST_GROUP", "all")
if TEST_GROUP == "runtime_tail"
    for file in ("final_interval","geometry","instances","storage","model","control_cache",
            "robust_data","robust_inventory","robust_support","support_recovery","robust_backend",
            "solver","adaptive_beta","spectral_repair","trial_precision","comparators",
            "comparator_parameters","candidate_retry","experiment_grid","experiment_inputs",
            "experiment_timing","experiment_store","experiment_report","experiment_runner",
            "certificate_timing","experiment_rate_data")
        include("test_"*file*".jl")
    end
    exit()
end
if TEST_GROUP == "release_assets"
    include("test_release_assets_sd.jl")
    exit()
end
if TEST_GROUP in ("all","output_checks")
    isfile(joinpath(@__DIR__,"test_output_checks.jl")) && include("test_output_checks.jl")
end
if TEST_GROUP in ("all","public_runtime")
    include("test_public_runtime.jl")
end

if TEST_GROUP in ("all","sd_front","sd_front_solver")
    include("test_sd_front.jl")
end
if TEST_GROUP in ("all","sd_front","sd_front_workflow") && isfile(joinpath(@__DIR__,"test_sd_front_workflow.jl"))
    include("test_sd_front_workflow.jl")
end

if TEST_GROUP in ("all","sqpgs","spd_sqpgs","spd_sqpgs_core")
    include("test_sqpgs.jl")
end
if TEST_GROUP in ("all","sqpgs","spd_sqpgs","sqpgs_qp")
    include("test_sqpgs_qp.jl")
end
if TEST_GROUP in ("all","spd_sqpgs","spd_sqpgs_adapter")
    include("test_spd_sqpgs.jl")
end
if TEST_GROUP in ("all","spd_sqpgs","spd_sqpgs_runner")
    include("test_spd_sqpgs_runner.jl")
end
if TEST_GROUP in ("all","spd_sqpgs","paper_spd_sqpgs")
    if !isdefined(@__MODULE__,:NumericsResults)
        include(joinpath(@__DIR__,"..","analysis","NumericsResults.jl"))
    end
    include("test_paper_spd_sqpgs.jl")
end

if TEST_GROUP in ("all","p2_initializations","p2_initialization_runner")
    include("test_p2_initializations.jl")
end
if TEST_GROUP in ("all","p2_initializations","p2_initialization_report")
    if !isdefined(@__MODULE__,:NumericsResults)
        include(joinpath(@__DIR__,"..","analysis","NumericsResults.jl"))
    end
    include("test_p2_initialization_report.jl")
end


if TEST_GROUP in ("all","spd","spd_problem")
    include("test_spd_problem.jl")
end
if TEST_GROUP in ("all","spd","spd_oracle")
    include("test_spd_oracle.jl")
end
if TEST_GROUP in ("all","spd","spd_methods")
    include("test_spd_methods.jl")
end
if TEST_GROUP in ("all","spd","spd_runner")
    include("test_spd_runner.jl")
end

if TEST_GROUP in ("all","plane","plane_problem")
    include("test_plane_problem.jl")
end
if TEST_GROUP in ("all","plane","plane_oracle")
    include("test_plane_oracle.jl")
end
if TEST_GROUP in ("all","plane","plane_methods")
    include("test_plane_methods.jl")
end
if TEST_GROUP in ("all","plane","plane_runner")
    include("test_plane_runner.jl")
end

if TEST_GROUP in ("all","euclidean","euclidean_oracle")
    include("test_euclidean_oracle.jl")
end

if TEST_GROUP in ("all","euclidean","euclidean_runner")
    include("test_euclidean_runner.jl")
end

if TEST_GROUP in ("all","euclidean","euclidean_methods")
    include("test_euclidean_methods.jl")
end
if TEST_GROUP in ("all","paper_report")
    if !isdefined(@__MODULE__, :NumericsResults)
        include(joinpath(@__DIR__,"..","analysis","NumericsResults.jl"))
    end
    include("test_paper_report.jl")
    include("test_paper_presentation.jl")
    include("test_paper_presentation_data.jl")
    include("test_paper_presentation_tables.jl")
    include("test_paper_publication.jl")
    include("test_paper_figures.jl")
    include("test_paper_savings_extension.jl")
    include("test_paper_rate_data.jl")
end

if TEST_GROUP in ("all","compact_results","compact_store")
    include("test_compact_results.jl")
end


if TEST_GROUP in ("all","experiment","deadline_overruns")
    include("test_deadline_overruns.jl")
end
if TEST_GROUP in ("all","experiment","deadline_overruns","deadline_clock")
    include("test_deadline_clock.jl")
end
if TEST_GROUP in ("all","experiment","deadline_overruns","deadline_resources")
    include("test_deadline_resources.jl")
end
if TEST_GROUP in ("all","experiment","deadline_overruns","deadline_bigfloat")
    include("test_deadline_bigfloat.jl")
end
if TEST_GROUP in ("all","experiment","deadline_overruns","deadline_origin")
    include("test_deadline_origin.jl")
end

if TEST_GROUP in ("all","robust_native_candidates")
    include("test_robust_native_candidates.jl")
end
if TEST_GROUP in ("all","oracle_statistics")
    include("test_oracle_statistics.jl")
end
if TEST_GROUP in ("all","final_interval")
    include("test_final_interval.jl")
end

if TEST_GROUP in ("all","foundations")
@testset "ProxGradCMOPHM" begin

    # ── Types ───────────────────────────────────────────────────────────────
    @testset "make_result" begin
        r = make_result(converged=false, iterations=0, f_evals=0,
                        cpu_time=0.0, x=[1.0, 2.0], flag=:error)
        @test r isa SolverResult
        @test !r.converged
        @test r.flag == :error
        @test isempty(r.history)
    end

    # ── Config Hashing ──────────────────────────────────────────────────────
    @testset "Config hash" begin
        params = (alpha=0.5, beta=0.1)
        h, input = make_config_hash("ALGO", "1.0.0", params, 1e-6, 1000)
    @test length(h) == 64
        @test startswith(input, "proxgrad-hm-config-v2\n")
        # Parameter order does not matter
        @test make_config_hash("ALGO", "1.0.0", (beta=0.1, alpha=0.5), 1e-6, 1000)[1] == h
        # Method, version, parameters, tolerance, and iteration cap all change the hash
        @test make_config_hash("OTHER", "1.0.0", params, 1e-6, 1000)[1] != h
        @test make_config_hash("ALGO", "1.0.1", params, 1e-6, 1000)[1] != h
        @test make_config_hash("ALGO", "1.0.0", (alpha=0.6, beta=0.1), 1e-6, 1000)[1] != h
        @test make_config_hash("ALGO", "1.0.0", params, 1e-8, 1000)[1] != h
        @test make_config_hash("ALGO", "1.0.0", params, 1e-6, 2000)[1] != h
    end

    # ── Experiment Database ─────────────────────────────────────────────────
    @testset "Database round trip" begin
        mktempdir() do dir
            db = open_db(joinpath(dir, "test.db"))
            params = (alpha=0.5,)
            h, input = make_config_hash("ALGO", "1.0.0", params, 1e-6, 100)
            ensure_config!(db, h, "ALGO", "1.0.0", params, 1e-6, 100, input)
            ensure_config!(db, h, "ALGO", "1.0.0", params, 1e-6, 100, input)  # idempotent
            @test !is_done(db, h, "P1", 10, "x0")

            r = make_result(converged=true, iterations=3, f_evals=7, cpu_time=0.01,
                            x=zeros(10), flag=:converged,
                            history=[IterRecord(k, 2k, 0.001k) for k in 1:3])
            insert_result!(db, h, "P1", 10, "x0", "run-1", r)
            insert_history!(db, h, "P1", 10, "x0", r.history)
            @test is_done(db, h, "P1", 10, "x0")
            @test export_results_csv(db, joinpath(dir, "export.csv")) == 1

            DBInterface.close!(db)
        end
    end

    # ── I/O Utilities ───────────────────────────────────────────────────────
    @testset "TeeIO" begin
        primary, secondary = IOBuffer(), IOBuffer()
        tee = TeeIO(primary, secondary)
        @test write(tee, UInt8('A')) == 1
        print(tee, 'β')
        println(tee)
        println(tee, "hello")
        flush(tee)
        @test String(take!(primary)) == "Aβ\nhello\n"
        @test String(take!(secondary)) == "Aβ\nhello\n"

        @testset "Logging setup and teardown" begin
            mktempdir() do dir
                console_path = joinpath(dir, "console.log")
                logpath = ""
                contents = ""
                open(console_path, "w") do console
                    redirect_stdout(console) do
                        logpath, tee, logfile = setup_logging("unit"; logdir=joinpath(dir, "logs"))
                        try
                            @test isopen(tee)
                            println(tee)
                            print(tee, 'λ')
                            println(tee, " = ", 3)
                        finally
                            teardown_logging(tee, logpath)
                        end
                        @test !isopen(logfile)
                        @test !isopen(tee)
                        @test isopen(console)
                        contents = read(logpath, String)
                        @test occursin("λ = 3\n", contents)
                    end
                end
                @test read(console_path, String) == contents * "Log saved to: $logpath\n"
            end
        end
    end

    # ── Derivative Checking ─────────────────────────────────────────────────
    @testset "check_derivatives" begin
        F(x) = [sum(abs2, x), sum(x)]
        JF(x) = vcat(2 .* x', ones(length(x))')
        JF_wrong(x) = vcat(3 .* x', ones(length(x))')
        x = [1.0, -2.0, 0.5]
        @test check_derivatives(F, JF, x)[1] < 1e-6
        @test check_derivatives(F, JF_wrong, x)[1] > 1e-2
    end

    # ── Problems and Solver ─────────────────────────────────────────────────

end  # @testset "ProxGradCMOPHM"
end

if TEST_GROUP in ("all","geometry")
    include("test_geometry.jl")
end
if TEST_GROUP in ("all","instances")
    include("test_instances.jl")
    include("test_storage.jl")
end
if TEST_GROUP in ("all","model")
    include("test_model.jl")
end
if TEST_GROUP in ("all","controls")
    include("test_control_cache.jl")
end
if TEST_GROUP in ("all","robust_data")
    include("test_robust_data.jl")
end
if TEST_GROUP in ("all","robust_data","robust_inventory")
    include("test_robust_inventory.jl")
end
if TEST_GROUP in ("all","robust_support")
    include("test_robust_support.jl")
end
if TEST_GROUP in ("all","support_recovery")
    include("test_support_recovery.jl")
end
if TEST_GROUP in ("all","robust_backend")
    include("test_robust_backend.jl")
end
if TEST_GROUP in ("all","solver")
    include("test_solver.jl")
end
if TEST_GROUP in ("all","adaptive_beta")
    include("test_adaptive_beta.jl")
end
if TEST_GROUP in ("all","spectral_repair")
    include("test_spectral_repair.jl")
end
if TEST_GROUP in ("all","trial_precision")
    include("test_trial_precision.jl")
end
if TEST_GROUP in ("all","comparators")
    include("test_comparators.jl")
end
if TEST_GROUP in ("all","comparator_parameters")
    include("test_comparator_parameters.jl")
end
if TEST_GROUP in ("all","candidate_retry")
    include("test_candidate_retry.jl")
end
if TEST_GROUP in ("all","experiment","experiment_grid")
    include("test_experiment_grid.jl")
    include("test_experiment_inputs.jl")
end
if TEST_GROUP in ("all","experiment","experiment_timing")
    include("test_experiment_timing.jl")
end
if TEST_GROUP in ("all","experiment","experiment_store")
    include("test_experiment_store.jl")
end
if TEST_GROUP in ("all","experiment","experiment_report")
    include("test_experiment_report.jl")
end
if TEST_GROUP in ("all","experiment","experiment_runner")
    include("test_experiment_runner.jl")
end
if TEST_GROUP in ("all","experiment","certificate_timing")
    include("test_certificate_timing.jl")
end
if TEST_GROUP in ("all","experiment","experiment_rate_data")
    include("test_experiment_rate_data.jl")
end
