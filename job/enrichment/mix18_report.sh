#!/usr/bin/env bash
# Start from the RCC project root.
set -eo pipefail
umask 077
engine=enrich_mix18
logs=enrichment/comparison/mix18/logs
if [[ $engine == enrich_segdup ]]; then
  logs=enrichment/comparison/mix18_segdup/logs
  export MIX_WORKERS=${MIX_WORKERS:-64} MIX_PARALLEL=${MIX_PARALLEL:-4}
  [[ -s "$engine/segdup.R" ]] || { echo "Missing segmental duplication code" >&2; exit 1; }
fi
export MIX_WORKERS=${MIX_WORKERS:-32}
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
common=(--parsable --account="${MIX_ACCOUNT:-pi-dfreedman}" --partition=caslake
        --mem=64G --cpus-per-task=2 --output="$logs/%x_%A_%a.log" --export=ALL
        --chdir="$(pwd -P)")
case "${1:-}" in
  pilot|full|start)
    sha256sum -c "$engine/SHA256SUMS"
    mkdir -p "$logs"
    gate=()
    if [[ $1 == start ]]; then
      bash "$engine/run.sh" preflight
      pilot=$(sbatch "${common[@]}" --job-name=mx18pilot --time=02:00:00 "$engine/run.sh" _pilot)
      pilot=${pilot%%;*}
      [[ $pilot =~ ^[0-9]+$ ]] || { echo "Check pilot submission $pilot" >&2; exit 1; }
      echo "Pilot $pilot. Workers depend on pilot success."
      gate=(--dependency="afterok:$pilot" --kill-on-invalid-dep=yes)
    fi
    if [[ $1 == pilot ]]; then
      sbatch "${common[@]}" --job-name=mx18pilot --time=02:00:00 "$engine/run.sh" _pilot
    else
      submission=$(sbatch "${common[@]}" "${gate[@]}" --job-name=mx18 --time=23:00:00 \
        --array="1-$MIX_WORKERS%${MIX_PARALLEL:-6}" "$engine/run.sh" _worker)
      id=${submission%%;*}
      [[ $id =~ ^[0-9]+$ ]] || { echo "Check sbatch response $submission" >&2; exit 1; }
      echo "Worker array $id"
      sbatch "${common[@]}" --job-name=mx18report --time=04:00:00 \
        --dependency="afterok:$id" --kill-on-invalid-dep=yes "$engine/run.sh" _combine
    fi
    ;;
  _pilot|_worker|_combine|preflight)
    module load R/4.2.0
    module load gsl
    if [[ -n ${SLURM_TMPDIR:-} ]]; then export TMPDIR="$SLURM_TMPDIR"; fi
    case "$1" in
      preflight) sha256sum -c "$engine/SHA256SUMS"; exec Rscript --vanilla "$engine/run.R" preflight ;;
      _pilot) exec Rscript --vanilla "$engine/run.R" pilot ;;
      _worker) exec Rscript --vanilla "$engine/run.R" run "${SLURM_ARRAY_TASK_ID:?}" "$MIX_WORKERS" ;;
      _combine) exec Rscript --vanilla "$engine/run.R" combine ;;
    esac
    ;;
  *) echo "Usage: bash $engine/run.sh start | preflight | pilot | full" >&2; exit 2 ;;
esac
