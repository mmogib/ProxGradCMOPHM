# ProxGradCMOPHM

Julia code and numerical observations for **A proximal-gradient method with an explicit line search for composite multiobjective optimization on Hadamard manifolds**, by M. Uddin, M. Alshahrani, Q. H. Ansari and O. P. Ferreira (2026). Please cite this title and these authors; machine-readable paper and software citations are in [CITATION.cff](CITATION.cff).

This repository implements the paper's Problems 1–4, comparison methods, trial-step initializations, and certified SD reference front. It produces Figures 1–2 and Tables 2–3 of the paper, and Figures S1–S3 and Tables S2–S3 of the Supplementary Material. The code and release assets can be downloaded without a GitHub account.

## Install and test

Use **Julia 1.10.12**, one Julia thread and one BLAS thread. The experiment drivers set the BLAS thread count. Clone over public HTTPS, then run the installation and test commands:

```sh
git clone https://github.com/mmogib/ProxGradCMOPHM.git
cd ProxGradCMOPHM
julia --threads=1 --project=. -e 'using Pkg; Pkg.instantiate()'
julia --threads=1 --project=analysis/report -e 'using Pkg; Pkg.instantiate()'
julia --threads=1 --project=. scripts/smoke_test.jl
julia --threads=1 --project=. test/runtests.jl
julia --threads=1 --project=analysis/report -e 'ENV["PROXGRAD_TEST_GROUP"]="paper_publication"; ENV["PROXGRAD_TEST_REPORT_PLOTS"]="1"; include("test/runtests.jl")'
```

The separate `analysis/report` environment supplies CairoMakie without adding plotting dependencies to the solvers. The renderer uses ordinary CairoMakie output and restores the paper's recorded PDF creation dates, updating only the compressed metadata and its cross-reference offsets. Tests check this against native PDF bytes. Tests use bounded fixtures; the experiment commands below run the paper's workloads.

## Reproduce from the released observations

These shell commands download the four assets over public HTTPS with `curl`; no GitHub login is needed. On Windows PowerShell, use `curl.exe` for the curl commands.

```sh
mkdir -p results
curl -fL -o results/numerics.sqlite https://github.com/mmogib/ProxGradCMOPHM/releases/download/v1.0.0-rc.3/numerics.sqlite
curl -fL -o results/front.json https://github.com/mmogib/ProxGradCMOPHM/releases/download/v1.0.0-rc.3/front.json
curl -fL -o results/sd_front.sqlite https://github.com/mmogib/ProxGradCMOPHM/releases/download/v1.0.0-rc.3/sd_front.sqlite
curl -fL -o results/SHA256SUMS https://github.com/mmogib/ProxGradCMOPHM/releases/download/v1.0.0-rc.3/SHA256SUMS
julia --threads=1 --project=. scripts/check_assets.jl --directory=results
mkdir -p results/reference/sd
cp results/sd_front.sqlite results/reference/sd/sd_front.sqlite
julia --threads=1 --project=. scripts/reference_front.jl --database=results/numerics.sqlite --output=results/reference/sd
julia --threads=1 --project=analysis/report scripts/reproduce_paper.jl --database=results/numerics.sqlite --front=results/reference/sd/front.json --output=results/paper
julia --threads=1 --project=. scripts/check_outputs.jl --output=results/paper
julia --threads=1 --project=. scripts/check_assets.jl --directory=results
```

If you already use the [GitHub CLI](https://cli.github.com/), you can replace the four curl commands with:

```sh
gh release download v1.0.0-rc.3 --repo mmogib/ProxGradCMOPHM --dir results --pattern numerics.sqlite --pattern front.json --pattern sd_front.sqlite --pattern SHA256SUMS
```

The database contains the saved numerical observations. The SD cache contains 3,359 independently checked certificates and 2,806 front points. The reference command verifies and reuses a **copy** of the cache and writes the regenerated front under `results/reference/sd/`. The reporter reads **`results/reference/sd/front.json`**. The downloaded `results/front.json`, database and cache remain untouched, so the final asset checksum check still passes. Reporting reads the database without modifying it. Outputs go to `results/paper`; `check_outputs.jl` compares all nine files with the SHA-256 values for the paper and Supplementary Material in `data/publication/artifacts.json`.

Allow about a minute for reporting after compilation: the saved report invocation took 34 seconds on the paper's hardware. Verifying the released certificates took 21 seconds in a read-only test; initial compilation adds time.

## Rerun one problem

For example, run Problem 3 into a new database:

```sh
julia --threads=1 --project=. scripts/run_problem3.jl --database=results/problem3.sqlite
```

The saved Problem 3 runs, including the two initial-direction paths for Figure 2, total **3.59 hours** of measured solver and assessment time. Replace `3` with `1`, `2` or `4` for another problem. Each driver resumes by skipping committed terminal outcomes. Problem 2 also retains its resumable measurement database alongside the compact database; retain both files when resuming it.

## Rerun everything

Use a new destination rather than the downloaded observations:

```sh
julia --threads=1 --project=. scripts/run_problem2.jl --database=results/rerun.sqlite
julia --threads=1 --project=. scripts/run_initializations.jl --database=results/rerun.sqlite
julia --threads=1 --project=. scripts/run_problem1.jl --database=results/rerun.sqlite
julia --threads=1 --project=. scripts/run_problem3.jl --database=results/rerun.sqlite
julia --threads=1 --project=. scripts/run_problem4.jl --database=results/rerun.sqlite
julia --threads=1 --project=. scripts/reference_front.jl --database=results/rerun.sqlite --output=results/rerun-reference
julia --threads=1 --project=analysis/report scripts/reproduce_paper.jl --database=results/rerun.sqlite --front=results/rerun-reference/front.json --output=results/rerun-paper
```

The paper used an Intel Core i9-9900K (3.6 GHz), 32 GB RAM and Windows 11, with Julia 1.10.12, one Julia thread and one BLAS thread. Summed inclusive times from the saved selected observations are:

| Workload | Runs | Measured time |
|---|---:|---:|
| Problem 1 | 6,905 | 14.22 h |
| Problem 2, standard initialization | 23,820 | 120.05 h |
| Problem 2, the other trial-step initializations | 7,680 | 32.23 h |
| Problem 3, including Figure 2 paths | 4,598 | 3.59 h |
| Problem 4, SQP-GS | 1,920 | 13.26 h |
| Total | 44,923 | **183.35 h (7.64 days)** |

These are sums of recorded solver/assessment times. Warm-up, compilation, database I/O and reference-front construction add elapsed time. SD reference construction did not retain an elapsed timer. Rerunning can change time-limited outcomes; exact-byte reproduction uses the released observations. Committed runs and SD certificates are resumable.

The released compact database is about 629 MiB. A full Problem 2 rerun also stores detailed measurement records; the saved workload occupied about 65 GiB before compaction.

## Working with the database

Open `results/numerics.sqlite` read-only. It contains 46,843 stored runs; the reporter selects 44,923, including the eight Problem 3 paths used in Figure 2. The other **1,920 runs are earlier Problem 4 local-solver observations** retained in the asset. Their setting keys lack `__spd_sqpgs_v1`; the paper's 1,920 SQP-GS runs have that suffix. The reporter uses only the SQP-GS set for Problem 4.

| Table | Useful columns and purpose |
|---|---|
| `instances` | `instance_id`, `problem` (`P1`–`P4`), `block`, `instance_key`, `parameters_json`; `data` stores input arrays. |
| `starts` | `start_id`, `instance_id`, `source_start_id`, `x0`; `source_start_id` is the start index local to an instance. |
| `settings` | `setting_id`, `setting_key`, `method`, `control`, `beta_rule`, `initialization`, `selection_json`, `parameters_json`. |
| `runs` | Join by `instance_id`, `start_id`, `setting_id`; select `status`, `iterations`, `model_solves`, `primary_seconds`, `inclusive_seconds`, `process_cpu_seconds`, `counters_json`, `times_json`, `caps_json`, `final_x_json`, `final_f_json`, `final_interval_json`. |
| `traces` | `run_id`, `sequence`, `k`, `beta`, reference/native criticality and direction-norm bounds: histories for Figure S2 of the Supplementary Material. |
| `paths` | `run_id`, `k`, `point_json`: Figure 2 paths for Problem 3 block `two_minimizer`. |
| `local_results` | `run_id`, `measure`, `source`, `reason`, `box_activity_json`: Problem 4 local stopping evidence; its passing status is `local_threshold_met`. |
| `sessions` | Session identifiers and software/hardware provenance. |
| `spd_sqpgs_audits_v1` | Saved SQP-GS stopping-audit records, keyed by `run_id` and `seed_id`; details are in `payload_json`. |

For an overview excluding the earlier Problem 4 solver, use this SQL:

```sql
SELECT i.problem, i.block, t.setting_key, t.initialization, r.status, COUNT(*) AS runs
FROM runs r
JOIN instances i USING (instance_id)
JOIN settings t USING (setting_id)
WHERE i.problem <> 'P4'
   OR substr(t.setting_key, -length('__spd_sqpgs_v1')) = '__spd_sqpgs_v1'
GROUP BY i.problem, i.block, t.setting_key, t.initialization, r.status;
```

Table 2 and Figure 1 of the paper, and Figure S1 of the Supplementary Material, use standard initialization `G0` and the paper's method/instance eligibility, excluding the separate scalarization and two-minimizer examples. Table 3 of the paper pairs the explicit method with Composite acceptance and Re-solve and reads the work/timing columns. Table S2 of the Supplementary Material compares `G0`/`G1`/`G2` for fixed/spectral (N0)/(N3) on matching input/start pairs. Figure S2 of the Supplementary Material joins `traces` to Problem 2 main/C¹ runs; Figure 2 of the paper uses `paths`. Table S3 and Figure S3 of the Supplementary Material use successful Problem 1 `fds`/`sd` endpoints in `final_f_json`, with scalarizations identified by `settings.method='scalarization'`. Exact cohort selection and weighting are defined by `paper_data` and the report functions in `analysis/paper_report.jl`; the SQL above only selects solver versions.

## Outputs and code names

| Output in `results/paper` | Location |
|---|---|
| `F1_profiles.pdf` | Paper, Figure 1: method comparisons |
| `F2_variant_profiles.pdf` | Supplementary Material, Figure S1: Algorithm 1 variants |
| `F3_rates.pdf` | Supplementary Material, Figure S2: criticality and direction norms |
| `F4_paths.pdf` | Paper, Figure 2: the two initial directions |
| `F5_fronts.pdf` | Supplementary Material, Figure S3: objective fronts |
| `T2_success.tex` | Paper, Table 2: successful runs |
| `T3_savings.tex` | Paper, Table 3: acceptance and model-solve costs |
| `T4_initialization.tex` | Supplementary Material, Table S2: trial-step initialization |
| `T5_fronts.tex` | Supplementary Material, Table S3: front measures |

Table 1 of the paper (test problems) and Table S1 of the Supplementary Material (methods and parameters) are typed in the LaTeX sources and are not code outputs.

The stored setting keys map to the method labels in Table S1 of the Supplementary Material as follows. `fixed` means β=1, `spectral` means the safeguarded spectral rule; `n0`–`n3` mean (N0)–(N3). Initializations `G0`, `G1`, `G2` are the standard and two alternative trial-step initializations of Table S2 of the Supplementary Material. Trial-step variants append `__G1` or `__G2` to the keys below; Problem 4 SQP-GS keys append `__spd_sqpgs_v1`.

| Stored key | Paper label |
|---|---|
| `explicit_n*_fixed`, `explicit_n*_spectral` | Ours, with the stated control and β rule |
| `objective_n3_*` | Composite acceptance |
| `parameter_*` | Re-solve |
| `lipschitz` | Liu et al. |
| `regularization` | Trust region |
| `cg_armijo`, `cg_nonmonotone` | GCG, Armijo / nonmonotone |
| `bento_subgradient` | Subgradient |
| `tanabe_armijo` | Tanabe et al. |
| `bello_explicit` | Bello-Cruz et al. |
| `chen_average` | Chen et al. |
| `peng_max`, `peng_average` | Peng et al., max-type / average-type |
| `zhao_gumo` | Zhao et al. |
| `scalarization` | Scalarization |

`src/` contains the solvers and input generators; `analysis/` contains experiment drivers and reporting; `scripts/` contains commands; `test/` contains tests; `data/` contains the required archived inputs and publication metadata. Generated databases, logs and outputs belong in ignored `results/`.

## License and third-party code

The authors' code and released data are provided under the [MIT license](LICENSE). The Julia SQP-GS iteration in `src/sqpgs.jl` is translated from Frank E. Curtis's SLQP-GS v1.3, upstream revision `56522426086b6ff98322b580e7cb97723e4b10bc`. Its MIT copyright and permission notice are preserved in [licenses/SLQPGS.txt](licenses/SLQPGS.txt). MATLAB is not needed to run this package; the translation-comparison workflow is omitted. Julia dependencies retain their own licenses.
