module ProxGradCMOPHM

# === Imports ===
using LinearAlgebra, Printf, Random, Statistics, Dates
using SQLite, SHA, DBInterface, DataFrames, CSV
using JSON, StableRNGs, SparseArrays, TOML
import IntervalArithmetic as IA
import JuMP, HiGHS, Clarabel
import NLopt

# === Includes (dependency order) ===
include("types.jl")
include("geometry.jl")
include("instances.jl")
include("archive.jl")
include("robust_archives.jl")
include("evaluation.jl")
include("oracle_statistics.jl")
include("support.jl")
include("subproblem.jl")
include("robust_model.jl")
include("adaptive_beta.jl")
include("solver.jl")
include("comparator_parameters.jl")
include("comparators.jl")
include("euclidean_problem.jl")
include("euclidean_oracle.jl")
include("euclidean_methods.jl")
include("plane_problem.jl")
include("plane_oracle.jl")
include("plane_methods.jl")
include("spd_problem.jl")
include("sqpgs.jl")
include("sqpgs_qp.jl")
include("spd_oracle.jl")
include("spd_sqpgs.jl")
include("spd_methods.jl")
include("utils.jl")
include("io_utils.jl")
include("benchmark.jl")
include("runtime_support.jl")
include("experiment_grid.jl")
include("experiment_inputs.jl")
include("experiment_store.jl")
include("experiment_timing.jl")
include("experiment_report.jl")
include("experiment_support_recovery.jl")
include("experiment_runner.jl")
include("experiment_warmup.jl")
include("experiment_rate_data.jl")

# === Exports ===
export
    # Types
    SolverResult, IterRecord, make_result,
    ProductPoint, ProductDirection, hyperbolic_point, hyperbolic_frame,
    hyperbolic_distance, hyperbolic_exp, hyperbolic_exp_origin, hyperbolic_log,
    hyperbolic_transport,
    product_step,
    P2Problem, protocol_seed, generate_instance, generate_starts, p2_structures,
    SupportPolytope, robust_configurations, RobustArchiveRecord, robust_archive_key,
    prepare_robust_archives, load_robust_catalog, resolve_robust_archive, load_robust_input,
    SupportCertificate, solve_support, certify_support, support_feasible,
    instance_hash, start_hash, save_instance, load_instance, resolve_archive_path,
    register_instance!, ensure_environment!, next_attempt, insert_run!,
    export_runs_csv, summarize_runs,
    L1Model, RobustModel, ModelCertificate, solve_model, model_value, certify_direction,
    refine_certificate!, smooth_values, smooth_gradients,
    P2Config, P2_VERSION, P2_DEFAULTS, solve_p2, initial_alpha,
    ComparatorConfig, COMPARATOR_VERSION, COMPARATOR_DEFAULTS, solve_comparator, liu_parameter,
    EuclideanProblem, EuclideanLedger, euclidean_instance, euclidean_starts,
    euclidean_scalarization, euclidean_smooth, euclidean_gradients, euclidean_support,
    euclidean_values, euclidean_lipschitz, euclidean_front_check, euclidean_data,
    euclidean_from_data, euclidean_warmup_problem, euclidean_bounds,
    euclidean_model, euclidean_refine!, euclidean_direction_bounds, euclidean_checkpoint!, euclidean_settings,
    solve_euclidean, EUCLIDEAN_METHOD_VERSION, EUCLIDEAN_METHOD_DEFAULTS,
    PlaneProblem, plane_instance, plane_data, plane_from_data, plane_starts,
    plane_projection_checks, plane_two_minimizer, plane_feasible, plane_bounds,
    plane_gradients, plane_subgradients, plane_step, plane_point, plane_endpoint,
    plane_liu_info, plane_spectral_pair, plane_model, plane_refine!, plane_direction_bounds,
    plane_settings, solve_plane, PLANE_METHOD_VERSION, PLANE_METHOD_DEFAULTS,
    SPDProblem, spd_instance, spd_data, spd_from_data, spd_starts,
    spd_pack, spd_unpack, spd_point, spd_step, spd_endpoint, spd_log,
    spd_feasible, spd_bounds, spd_gradients, spd_penalty_gradients, spd_transport,
    spd_spectral_pair, spd_liu_info, spd_activity,
    SPDLocalModel, spd_model, SPD_ORACLE_DEFAULTS,
    spd_sqpgs_model, SPD_SQPGS_VERSION, SPD_SQPGS_DEFAULTS,
    SQPGS_VERSION, SQPGS_DEFAULTS, SQPGSPortableRNG, sqpgs_uniform!, sqpgs_ball!, sqpgs_solve,
    spd_settings, solve_spd, SPD_METHOD_VERSION, SPD_METHOD_DEFAULTS,
    experiment_settings, experiment_pairs, experiment_grid, experiment_work,
    prepare_experiment_inputs, read_experiment_manifest, experiment_input,
    experiment_warmup!, runtime_guard, runtime_environment,
    # Utilities
    check_derivatives, format_elapsed,
    # Logging
    TeeIO, setup_logging, teardown_logging,
    # Experiment database
    default_db_path, open_db, make_config_hash, ensure_config!, is_done,
    insert_result!, insert_history!, export_results_csv, print_summary

end # module
