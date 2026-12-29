#!/usr/bin/env bash
# Run at the original susie_mix root. Submit only with 'pilot' or 'full'.
set -eo pipefail
umask 077
driver=script/generate_summary/susie_mix/run_iteration18.R
runner=job/generate_summary/mix18.sh
root=$(pwd -P)
if [[ ! -f "$driver" || ! -f "$runner" || ! -f results_em/iteration_018/manifest.csv ]]; then
  echo "Expected the original susie_mix project and MIX 018 manifest." >&2
  exit 1
fi
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
export MIX_WORKERS=${MIX_WORKERS:-32}
if [[ -z ${MIX_SNP_TRACK+x} && -f slider_fit_npmle_unimod/summaries/followup/enrichment/latest_verified.txt ]]; then
  MIX_SNP_TRACK=verified_bed
fi
export MIX_SNP_TRACK="${MIX_SNP_TRACK:-}"
logs=summary/susie_mix/iteration_018_snp/logs
common=(--parsable --chdir="$root" --account="${MIX_ACCOUNT:-pi-dfreedman}" --partition=caslake
        --mem=64G --cpus-per-task=2 --output="$logs/%x_%A_%a.log" --export=ALL)
case "${1:-}" in
  pilot|full)
    mkdir -p "$logs"
    echo "Using annotation mode ${MIX_SNP_TRACK:-none}"
    if [[ $1 == pilot ]]; then
      sbatch "${common[@]}" --job-name=mix18_pilot --time=01:00:00 "$runner" _pilot
    else
      task=$(sbatch "${common[@]}" --job-name=mix18 --time=23:00:00 \
        --array="1-$MIX_WORKERS%${MIX_PARALLEL:-8}" "$runner" _worker)
      id=${task%%;*}
      [[ $id =~ ^[0-9]+$ ]] || { echo "Inspect sbatch output $task" >&2; exit 1; }
      echo "Array $id"
      sbatch "${common[@]}" --job-name=mix18_tables --time=04:00:00 \
        --dependency="afterok:$id" "$runner" _combine
    fi
    ;;
  _pilot|_worker|_combine)
    module load R/4.2.0
    module load gsl
    if [[ -n ${SLURM_TMPDIR:-} ]]; then export TMPDIR="$SLURM_TMPDIR"; fi
    case "$1" in
      _pilot) exec Rscript --vanilla "$driver" pilot ;;
      _worker) exec Rscript --vanilla "$driver" run "${SLURM_ARRAY_TASK_ID:?}" "$MIX_WORKERS" ;;
      _combine) exec Rscript --vanilla "$driver" combine ;;
    esac
    ;;
  *) echo "Usage: bash $runner pilot | full" >&2; exit 2 ;;
esac
