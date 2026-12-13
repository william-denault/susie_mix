#!/usr/bin/env bash
set -euo pipefail
module load R/4.2.0
module load gsl
unset R_LIBS R_LIBS_USER
export R_LIBS_USER=/nonexistent/slider_fixed_prior_library
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 BLIS_NUM_THREADS=1
export OMP_THREAD_LIMIT=1 RCPP_PARALLEL_NUM_THREADS=1
project=$1
mode=$2
cd "$project"
code="$project/slider_fit_npmle_unimod/runtime"
out="$project/slider_fit_npmle_unimod/current"
export SUSIE_MIX_PROJECT_DIR="$project"
# Recovery moves the existing scan; do not create the destination before it runs.
if [[ "$mode" == recovery ]]; then
  exec python3 "$code/scan/recovery.py" control --project "$project" --token "${3:?Missing recovery token}"
fi
mkdir -p "$out/locks"
case "$mode" in
  controller)
    exec python3 "$code/scan/scheduler.py" control --project "$project" --resume-action "${3:-continue}"
    ;;
  gene)
    method=$3
    index=$4
    [[ "$method" == npmle || "$method" == unimodal ]] || exit 1
    [[ "$index" =~ ^[0-9]+$ ]] || exit 1
    exec 9>"$out/locks/gene_${method}_${index}.lock"
    flock -n 9 || { echo "This gene/method is already running." >&2; exit 1; }
    export SCAN_JOB_MEMORY_MIB=${SLURM_MEM_PER_NODE:?Missing memory allocation}
    export SCAN_PLINK_MEMORY_MIB=$((SCAN_JOB_MEMORY_MIB * 3 / 4))
    scratch=$(mktemp -d "${SLURM_TMPDIR:-${TMPDIR:-/tmp}}/slider_fixed.XXXXXXXX")
    Rscript --vanilla "$code/scan/run.R" "$project" gene "$method" "$index" "$scratch"
    rmdir "$scratch" 2>/dev/null || true
    ;;
  prepare)
    exec 9>"$out/locks/prepare.lock"
    flock -n 9 || { echo 'Another preparation is running.' >&2; exit 1; }
    exec Rscript --vanilla "$code/scan/run.R" "$project" prepare
    ;;
  worker)
    worker=${SLURM_ARRAY_TASK_ID:?Missing array task ID}
    workers=$3
    exec 9>"$out/locks/worker_${worker}.lock"
    flock -n 9 || { echo "Worker $worker is already running." >&2; exit 1; }
    export SCAN_JOB_MEMORY_MIB=${SLURM_MEM_PER_NODE:?Missing memory allocation}
    export SCAN_PLINK_MEMORY_MIB=$((SCAN_JOB_MEMORY_MIB * 3 / 4))
    scratch=$(mktemp -d "${SLURM_TMPDIR:-${TMPDIR:-/tmp}}/slider_fixed.XXXXXXXX")
    # R removes only its own PLINK intermediates; this directory is task-owned.
    Rscript --vanilla "$code/scan/run.R" "$project" worker "$worker" "$workers" "$scratch"
    rmdir "$scratch" 2>/dev/null || true
    ;;
  check)
    exec 9>"$out/locks/check.lock"
    flock -n 9 || exit 1
    exec Rscript --vanilla "$code/scan/run.R" "$project" check
    ;;
  analysis)
    task=${3:-${SLURM_ARRAY_TASK_ID:?Missing analysis task ID}}
    exec 9>"$out/locks/analysis_${task}.lock"
    flock -n 9 || { echo "Analysis $task is already running." >&2; exit 1; }
    exec Rscript --vanilla "$code/run_analysis.R" "$project" "$task"
    ;;
  *) echo "Unknown stage: $mode" >&2; exit 1 ;;
esac
