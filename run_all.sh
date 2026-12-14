#!/usr/bin/env bash
#
# run_all.sh -- regenerate every simulation result of the paper with one command.
#
#   ./run_all.sh                       # full design (paper settings)
#   ./run_all.sh -k "250" -t "1"       # one marker density, single thread
#   ./run_all.sh --dry-run             # print the commands without running them
#   ./run_all.sh --help
#
# Stages
#   1. benchmark : julia/benchmark.jl for every K in --markers and every thread
#                  count in --threads. With 1 thread: ssemQr (K <= --ssemqr-max-
#                  markers), BSSM and BL. With more threads: BSSM and BL only
#                  (run-time comparison). Thread counts run in ascending order,
#                  so the 1-thread run simulates the data that later runs re-use.
#   2. pip       : julia/benchmark_pip.jl for every K in --pip-markers.
#   3. analysis  : copies the R analysis scripts next to the results and runs
#                  them, producing the figures and tables of the paper.
#
# Every stage can be interrupted and restarted: runs already stored in the
# result workbooks are skipped (use --no-resume to recompute them).

set -euo pipefail

REPRO_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"

# ------------------------------------------------------------------ defaults --
MARKERS="250 500 800 1000 5000"
THREADS="1 4"
REPLICATES=10
SAMPLE_SIZES="10,100,500,1000,5000"
PIP_MARKERS="250"
PIP_THREADS=4                # as in the paper: the thread count changes the chains
PIP_SAMPLE_SIZES="10,100,500,1000,5000,10000,50000,100000,500000"
PIP_THRESHOLDS="0.5,0.7,0.9,0.95,0.99,0.999"
SSEMQR_MAX_MARKERS=1000      # ssemQr exhausted 188 GB of RAM at K = 5,000
OUTDIR="${REPRO_DIR}/results"
ANALYSIS_SRC="${REPRO_DIR}/../analyisis"
JULIA="${JULIA:-julia}"
RSCRIPT="${RSCRIPT:-Rscript}"
RUN_BENCHMARK=1; RUN_PIP=1; RUN_ANALYSIS=1
DRY_RUN=0; EXTRA_JULIA_ARGS=()

usage() {
  cat <<EOF
Usage: $(basename "$0") [options]

  -k, --markers "K1 K2 ..."      marker densities            [${MARKERS}]
  -t, --threads "T1 T2 ..."      Julia thread counts          [${THREADS}]
  -r, --replicates R             replicates per scenario      [${REPLICATES}]
  -n, --sample-sizes N1,N2,...   main-design sample sizes     [${SAMPLE_SIZES}]
      --pip-markers "K ..."      K for the PIP study ("" = none) [${PIP_MARKERS}]
      --pip-threads T            Julia threads of the PIP study [${PIP_THREADS}]
      --pip-sample-sizes N1,...  sample sizes of the PIP study
                                 [${PIP_SAMPLE_SIZES}]
      --pip-thresholds p1,...    PIP thresholds               [${PIP_THRESHOLDS}]
      --ssemqr-max-markers K     largest K at which ssemQr is run [${SSEMQR_MAX_MARKERS}]
  -o, --outdir DIR               output folder                [${OUTDIR}]
      --analysis-src DIR         folder with the R analysis scripts
                                 [${ANALYSIS_SRC}]
      --skip-benchmark | --skip-pip | --skip-analysis
      --keep-mcmc                keep GRN.jl MCMC sample files (large)
      --no-resume                recompute runs already present in the workbooks
      --dry-run                  print the commands only
  -h, --help

Environment: JULIA, RSCRIPT (executables), R_HOME (for RCall).
EOF
}

# ------------------------------------------------------------------- options --
while [[ $# -gt 0 ]]; do
  case "$1" in
    -k|--markers)          MARKERS="$2"; shift 2 ;;
    -t|--threads)          THREADS="$2"; shift 2 ;;
    -r|--replicates)       REPLICATES="$2"; shift 2 ;;
    -n|--sample-sizes)     SAMPLE_SIZES="$2"; shift 2 ;;
    --pip-markers)         PIP_MARKERS="$2"; shift 2 ;;
    --pip-threads)         PIP_THREADS="$2"; shift 2 ;;
    --pip-sample-sizes)    PIP_SAMPLE_SIZES="$2"; shift 2 ;;
    --pip-thresholds)      PIP_THRESHOLDS="$2"; shift 2 ;;
    --ssemqr-max-markers)  SSEMQR_MAX_MARKERS="$2"; shift 2 ;;
    -o|--outdir)           OUTDIR="$2"; shift 2 ;;
    --analysis-src)        ANALYSIS_SRC="$2"; shift 2 ;;
    --skip-benchmark)      RUN_BENCHMARK=0; shift ;;
    --skip-pip)            RUN_PIP=0; shift ;;
    --skip-analysis)       RUN_ANALYSIS=0; shift ;;
    --keep-mcmc)           EXTRA_JULIA_ARGS+=(--keep-mcmc); shift ;;
    --no-resume)           EXTRA_JULIA_ARGS+=(--no-resume); shift ;;
    --dry-run)             DRY_RUN=1; shift ;;
    -h|--help)             usage; exit 0 ;;
    *) echo "Unknown option: $1" >&2; usage >&2; exit 1 ;;
  esac
done

mkdir -p "${OUTDIR}/logs"
OUTDIR="$(cd "${OUTDIR}" && pwd)"
LOG_DIR="${OUTDIR}/logs"

log() { printf '[%s] %s\n' "$(date '+%Y-%m-%d %H:%M:%S')" "$*" | tee -a "${LOG_DIR}/run_all.log"; }

# run <logfile> <command...>: echo, then execute with output copied to the log.
run() {
  local logfile="$1"; shift
  log "\$ $*"
  if [[ ${DRY_RUN} -eq 1 ]]; then return 0; fi
  "$@" 2>&1 | tee -a "${LOG_DIR}/${logfile}"
}

# Julia invocation for <threads>; script arguments are appended by the caller.
# Arrays (not strings) keep paths with spaces intact.
julia_base() {  # julia_base <threads> <script>  -> sets JCMD
  JCMD=("${JULIA}" --project="${REPRO_DIR}" --threads="$1" "${REPRO_DIR}/julia/$2")
}
# Optional switches; expands to nothing when empty (safe under set -u).
extra_args() { EXTRA=(${EXTRA_JULIA_ARGS[@]+"${EXTRA_JULIA_ARGS[@]}"}); }

# Thread counts in ascending order (1-thread runs simulate the data first).
read -r -a THREAD_LIST <<< "$(tr ' ' '\n' <<< "${THREADS}" | sort -n | tr '\n' ' ')"

log "Output folder: ${OUTDIR}"
log "Markers: ${MARKERS} | threads: ${THREAD_LIST[*]} | replicates: ${REPLICATES}"

# --------------------------------------------------------- environment info --
if [[ ${DRY_RUN} -eq 0 ]]; then
  {
    echo "# run_all.sh started $(date)"; echo "# host: $(uname -a)"
    echo; echo "## Julia"; "${JULIA}" --project="${REPRO_DIR}" -e \
      'using InteractiveUtils, Pkg; versioninfo(); Pkg.status()' 2>&1 || true
    echo; echo "## R"; "${RSCRIPT}" -e 'suppressMessages(library(ssemQr)); sessionInfo()' 2>&1 || true
  } > "${LOG_DIR}/environment.txt"
fi

# ------------------------------------------------------- stage 1: benchmark --
if [[ ${RUN_BENCHMARK} -eq 1 ]]; then
  for K in ${MARKERS}; do
    for T in "${THREAD_LIST[@]}"; do
      if [[ "${T}" -eq 1 ]]; then
        if [[ "${K}" -le "${SSEMQR_MAX_MARKERS}" ]]; then
          METHODS="ssemQr,BSSM,BL"
        else
          METHODS="BSSM,BL"
          log "K = ${K} > ${SSEMQR_MAX_MARKERS}: ssemQr not run (memory exhaustion)."
        fi
      else
        METHODS="BSSM,BL"
      fi
      julia_base "${T}" benchmark.jl; extra_args
      run "benchmark_K${K}_T${T}.log" "${JCMD[@]}" \
          --markers "${K}" --methods "${METHODS}" --sample-sizes "${SAMPLE_SIZES}" \
          --replicates "${REPLICATES}" --outdir "${OUTDIR}" ${EXTRA[@]+"${EXTRA[@]}"}
    done
  done
fi

# ------------------------------------------------------------- stage 2: PIP --
if [[ ${RUN_PIP} -eq 1 && -n "${PIP_MARKERS// /}" ]]; then
  for K in ${PIP_MARKERS}; do
    julia_base "${PIP_THREADS}" benchmark_pip.jl; extra_args
    run "pip_K${K}.log" "${JCMD[@]}" \
        --markers "${K}" --sample-sizes "${PIP_SAMPLE_SIZES}" \
        --thresholds "${PIP_THRESHOLDS}" --replicates "${REPLICATES}" \
        --outdir "${OUTDIR}" ${EXTRA[@]+"${EXTRA[@]}"}
  done
fi

# -------------------------------------------------------- stage 3: analysis --
# The R scripts locate their inputs relative to their own folder
# (data/, data_multithread/, data_PIP/), so they are copied into OUTDIR.
if [[ ${RUN_ANALYSIS} -eq 1 ]]; then
  for script in sample_size_analysis_Bayessian_Lasso.R sample_size_PIP.R; do
    src="${ANALYSIS_SRC}/${script}"
    if [[ ! -f "${src}" ]]; then
      log "WARNING: ${src} not found; skipping ${script}."
      continue
    fi
    if [[ "${script}" == sample_size_PIP.R && ! -d "${OUTDIR}/data_PIP" && ${DRY_RUN} -eq 0 ]]; then
      log "No PIP results; skipping ${script}."
      continue
    fi
    [[ ${DRY_RUN} -eq 1 ]] || cp "${src}" "${OUTDIR}/${script}"
    run "analysis.log" "${RSCRIPT}" "${OUTDIR}/${script}"
  done
fi

log "Done. Workbooks: ${OUTDIR}/data*, figures: ${OUTDIR}/figures_*"
