# Reproducing the simulation benchmark of GRN.jl

This folder contains everything needed to regenerate the simulation results
of the paper *GRN.jl: Gene regulatory network inference and eQTL mapping with
sparse Bayesian structural equation modeling*. A single script
(`run_all.sh`) handles three stages:

1. **Benchmark.** Simulate the data, then fit `ssemQr`, the Bayesian
   spike-and-slab model (BSSM) and the Bayesian Lasso (BL). It covers every
   marker density K and sample size N, at 1 thread and at 4 threads.
2. **PIP sensitivity study.** Evaluate BSSM at several posterior inclusion
   probability (PIP) thresholds for K = 250, from N = 10 to N = 500,000.
3. **Analysis.** Produce the figures and summary tables of the paper.

## Folder structure

```
reproducibility/
├── README.md                     this file
├── run_all.sh                    runs the complete pipeline (stages 1-3)
├── julia/
│   ├── BenchmarkCommon.jl        shared code: design, seeds, simulation,
│   │                             model fitting, metrics, result files
│   ├── benchmark.jl              stage 1: simulation + ssemQr, BSSM and BL
│   └── benchmark_pip.jl          stage 2: BSSM across PIP thresholds
├── setup/
│   ├── install_julia_packages.jl creates the Julia environment (Project/Manifest.toml)
│   └── install_R_packages.R      installs ssemQr and the R analysis packages
└── results/                      created by the pipeline (see "Outputs")
```

Stage 3 uses the analysis scripts in `../analyisis/`
(`sample_size_analysis_Bayessian_Lasso.R` and `sample_size_PIP.R`) without
modification. `run_all.sh` copies them into `results/`, because they read
their input relative to their own location.

## Requirements

| Component | Version used | Notes |
|---|---|---|
| Julia | 1.13 | `julia` on the `PATH` (or set `JULIA=/path/to/julia`) |
| GRN.jl | the version used for the paper | installed from its repository by the setup script |
| R | 4.5.1 | `Rscript` on the `PATH` (or set `RSCRIPT=...`); `R_HOME` for RCall if needed |
| ssemQr | 0.1.2 | with fssemR 0.1.8, qtl 1.74, igraph 2.3.4, network 1.20.0, ggnetwork 0.5.14, Matrix 1.7.3 |
| Shell | bash | Linux, macOS, or Git Bash / WSL on Windows |

**Hardware.** The paper's runs used an Intel Core Ultra 9 285K CPU with
188 GB of RAM. Even with that much memory, `ssemQr` ran out of RAM at
K = 5,000, so the pipeline does not run it there (see `--ssemqr-max-markers`).

**Compute time.** On that machine, single-thread run times added up to:

| Part | Total time |
|---|---|
| ssemQr | 236 h |
| BSSM | 98 h |
| BL | 84 h |
| 4-thread BSSM + BL runs | 48 h |

The longest single fit was 8.3 h, an ssemQr run at K = 1,000 and N = 5,000.
By marker density, the 1-thread runs need about 31 h (K = 250), 27 h (500),
98 h (800), 130 h (1,000) and 132 h (5,000). The PIP study adds one BSSM fit
per dataset. Its extended sample sizes (N = 50,000 to 500,000) dominate its
cost and need tens of GB of memory.

## 1. Installation

```bash
cd reproducibility

# R packages (ssemQr from CRAN or, if archived, from github.com/Ivis4ml/ssemQr)
Rscript setup/install_R_packages.R

# Julia environment; GRN_JL_SOURCE = git URL or local path of GRN.jl,
# GRN_JL_REV = tag or commit used for the paper (recommended)
GRN_JL_SOURCE=<GRN.jl repository URL> GRN_JL_REV=<tag-or-commit> \
    julia setup/install_julia_packages.jl
```

The setup scripts write `Manifest.toml` and `setup/R_sessionInfo.txt`.
Archive both with the results, because they record the exact package versions.

## 2. Quick test (a few minutes)

```bash
./run_all.sh -k "250" -t "1" -r 1 -n 10,100 --pip-sample-sizes 100 \
             --pip-thresholds 0.5,0.9 -o results_test
```

This checks that R, ssemQr, RCall, GRN.jl and the analysis scripts work
together. It runs one replicate of the two smallest scenarios at K = 250.
`ssemQr` is expected to fail at N = 10, which is reported as a warning and
recorded as a row of missing values. Delete `results_test/` afterwards.

## 3. Complete pipeline

```bash
./run_all.sh                 # everything, with the paper's settings
./run_all.sh --dry-run       # list the commands that would be executed
./run_all.sh --help          # all options
```

Default settings, which are those of the paper:

| Setting | Value |
|---|---|
| Marker densities | K = 250, 500, 800, 1,000, 5,000 |
| Sample sizes | N = 10, 100, 500, 1,000, 5,000 |
| Replicates | 10 per scenario |
| Thread counts | 1 and 4 |
| ssemQr | K ≤ 1,000 only |
| PIP study | K = 250; N = 10 to 500,000; PIP thresholds 0.5, 0.7, 0.9, 0.95, 0.99, 0.999 |

The pipeline can be interrupted and restarted. Result workbooks are rewritten
after every replicate, and runs already stored in them are skipped. Use
`--no-resume` to recompute them.

### Running on a cluster

Marker densities are independent, so they can run as separate jobs that share
an output folder. Run the analysis once all jobs have finished:

```bash
# one job per K (benchmark only)
./run_all.sh -k "250"  --skip-pip --skip-analysis -o /shared/results
./run_all.sh -k "500"  --skip-pip --skip-analysis -o /shared/results
# ... 800, 1000, 5000

# PIP study (one job)
./run_all.sh --skip-benchmark --skip-analysis -o /shared/results

# figures and tables, after all jobs have finished
./run_all.sh --skip-benchmark --skip-pip -o /shared/results
```

For a given K, run the 1-thread and multi-thread benchmarks in the same job.
`run_all.sh` runs them in that order, so the multi-thread run reuses the
datasets written by the 1-thread run. Run times are only comparable between
jobs on identical, otherwise idle nodes.

### Running a single script

Both Julia scripts can also be called directly from `reproducibility/`:

```bash
julia --project=. --threads=1 julia/benchmark.jl --markers 800
julia --project=. --threads=4 julia/benchmark.jl --markers 800 --methods BSSM,BL
julia --project=. --threads=1 julia/benchmark_pip.jl --markers 250 --sample-sizes 10,100,500
julia --project=. julia/benchmark.jl --help
```

## Outputs

All outputs are written to `results/` (or `--outdir`):

| Path | Content | Used for |
|---|---|---|
| `data/benchmark_results_combined_<K>.xlsx` | ssemQr and BSSM (`GRN`) results, 1 thread | accuracy and run-time figures |
| `data/benchmark_results_combined_Laplace_<K>.xlsx` | BL (`GRN_Laplace`) results, 1 thread | accuracy and run-time figures |
| `data_multithread/benchmark_results_combined_multithread_<K>.xlsx` | BSSM and BL with 4 threads | run-time figure (dashed lines) |
| `data_PIP/benchmark_results_combined_PIP_250.xlsx` | BSSM at each PIP threshold | PIP sensitivity analysis |
| `simulated_data/K<K>/data_Sample_Size_<N>_rep<r>.rds` | simulated datasets (`randomeQTLdata` objects) | input of all methods |
| `ssemqr_estimates/K<K>/` | ssemQr estimates of Λ₁ (`B`) and Λ₂ (`F`) | — |
| `figures_Bayesian_Lasso/` | main and supplementary figures and tables | Figures 1–3, S1, S2 |
| `figures_PIP/` | PIP sensitivity figures and tables | PIP section |
| `logs/` | one log per run, `environment.txt` (Julia/R versions) | — |

The workbooks have one row per method × scenario × replicate × matrix
(`B` = Λ₁, the gene–gene network; `F` = Λ₂, the marker–gene matrix). The
method labels are `GRN` (BSSM), `GRN_Laplace` (BL) and `ssemQr`. Each row
stores the confusion-matrix counts, all evaluation metrics, the run time,
and metadata: priors, MCMC settings, seed, input file, selection rule,
number of markers and number of Julia threads. The R analysis selects the
metrics reported in the paper. It also applies the MCC = 0 convention when
the MCC denominator is zero.

## What is reproduced, and how exactly

**Simulated data are identical to those of the paper.** Each dataset is
generated by `ssemQr::randomeQTLdata` with:
- `p = 20` genes, `k = 60` causal eQTL, `sqtl = 60 / K`;
- the remaining settings as in the Methods;
- the seed `100000 × i + r`, where *r* is the replicate and *i* is the
  position of N in (10, 100, 500, 1,000, 5,000). For the extended PIP sample
  sizes, *i* is the position of N in (10,000, 50,000, 100,000, 500,000).

These are the seeds of the original runs. They are stored in the `seed`
column. As a spot check, the regenerated datasets had the same numbers of
true edges and true eQTL as the paper's datasets. We checked one replicate at
each marker density and at N = 10,000.

**ssemQr results are reproduced exactly.** ssemQr's cross-validation uses R's
random number generator. `benchmark.jl` therefore fits ssemQr immediately
after simulating each dataset, as the original runs did. A test re-run of
K = 250, N = 100, replicate 1 gave the same TP, FP, FN and MCC as the paper's
workbook. The non-convergence of ssemQr at N = 10 is also reproduced.

**GRN.jl results.** Before each BSSM or BL fit, Julia's global random number
generator is seeded with the dataset seed. With the same GRN.jl version and
1 thread, the chains are therefore reproducible. Note that a few BL runs of
the paper were relaunched with a different MCMC seed; the seed actually used
is recorded in each row of the paper's workbooks. Multi-threaded runs may
differ slightly because of scheduling, so they are used only for run times.

**Run times** depend on the hardware and on the load of the machine.

**Structural failures of ssemQr** are handled the same way as in the paper:
- At N = 10, ssemQr's error is caught and recorded as a row of missing values.
- At K = 5,000, ssemQr is not run (`--ssemqr-max-markers 1000`). Raising this
  limit reproduces the memory exhaustion, but it usually terminates the whole
  Julia process rather than producing an error that can be caught.

## Differences from the original working scripts

The code was consolidated from the four scripts used for the paper. Shared
code is now in `BenchmarkCommon.jl`, and BL is run in the same script as
ssemQr and BSSM. The model settings, seeds, selection rules and metric
definitions are unchanged. The following problems were fixed:

- **BL selection rule.** The BL script had the "top 10% of |posterior mean|"
  selection commented out. It is active here, as in the runs reported in the
  paper: 40 of 400 entries of Λ₁ are retained.
- **Run times in the PIP study.** The PIP workbook stored a placeholder run
  time (`elapsed_time_sec = 4`). The actual BSSM run time is now recorded.
  The PIP analysis does not use run times.
- **Invalid code.** `readRDS(data, file = ...)` and the duplicated keyword
  `priors = priors = ...` were corrected.
- **Hard-coded settings.** The marker density (`sqtl`) and sample sizes are
  now arguments instead of being edited in each script copy. The unused
  N = 10,000 level of the main design was dropped; this does not change any
  seed.
- **Disk use.** GRN.jl MCMC sample files are deleted after each fit
  (`--keep-mcmc` keeps them).
