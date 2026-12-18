#!/usr/bin/env bash
# Read-only postprocessing of the completed fixed-prior scan.
set -eo pipefail
umask 077
rel=script/analysis_slider_npmle_unimod
action=${1:-status}
mode=${2:-both}
case "$mode" in
  both|enrichment|coloc) ;;
  *) echo "Choose enrichment, coloc or both." >&2; exit 2 ;;
esac

if [[ "$action" == worker ]]; then
  # Slurm starts a spool copy. Use the project path saved at submission.
  cd "${3:?missing project}"
  phase=${4:?missing phase}
  sha256sum --quiet -c "$rel/FOLLOWUP_SHA256SUMS.txt"
  module load R/4.2.0
  module load gsl
  unset R_LIBS
  export R_LIBS_USER="${FU_R_LIBRARY:-/nonexistent/slider_fixed_prior_library}"
  export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 BLIS_NUM_THREADS=1
  export TMPDIR="${SLURM_TMPDIR:-${TMPDIR:-/tmp}}"
  exec Rscript --vanilla "$rel/followup.R" "$mode" "$phase" \
    "${SLURM_ARRAY_TASK_ID:-1}" "${SLURM_ARRAY_TASK_COUNT:-1}"
fi

set -u
project=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/.." && pwd)
cd "$project"
launcher="$project/job/slider_followup.sh"
home=slider_fit_npmle_unimod
export FU_INPUT="${FU_INPUT:-data/slider_enrichment_coloc}"
export FU_METHODS="${FU_METHODS:-both}"
[[ "$FU_METHODS" == npmle || "$FU_METHODS" == both ]] || { echo 'Choose FU_METHODS=npmle or both' >&2; exit 2; }
export FU_OUT="${FU_OUT:-$home/summaries/followup}"
out="$FU_OUT/$mode"
logs="$out/logs"
case "$action" in
  check) exec sha256sum -c "$rel/FOLLOWUP_SHA256SUMS.txt" ;;
  status|submit) ;;
  *) echo "Usage: bash job/slider_followup.sh [check|submit|status] [enrichment|coloc|both]" >&2; exit 2 ;;
esac
prefix="sldfu_${mode}_"
running() {
  squeue -h -u "$USER" -o '%i %j %T %M %R' | awk -v prefix="$prefix" 'index($2, prefix) == 1'
}
if [[ "$action" == status ]]; then
  running
  if [[ -s "$out/latest_jobs.txt" ]]; then cat "$out/latest_jobs.txt"; fi
  if [[ -s "$out/latest_verified.txt" ]]; then
    verified=$(<"$out/latest_verified.txt")
    printf 'Last verified results (may predate current jobs) %s\n' "$verified"
    cat "$verified/run_summary.csv"
  fi
  printf 'Logs in %s\n' "$logs"
  exit 0
fi

sha256sum --quiet -c "$rel/FOLLOWUP_SHA256SUMS.txt"
required=("$home/current/manifest.rds" "$home/current/SCAN_COMPLETE.rds")
if [[ "$mode" != coloc ]]; then required+=("$FU_INPUT/annotations.csv"); fi
deps=()
if [[ "$mode" != enrichment ]]; then
  if [[ -z "${FU_GWAS_DIR:-}" && ! -s "$FU_INPUT/gwas.csv" && -s "$FU_INPUT/latest_gwas.txt" ]]; then
    FU_GWAS_DIR=$(<"$FU_INPUT/latest_gwas.txt")
  fi
  export FU_GWAS_DIR="${FU_GWAS_DIR:-$FU_INPUT}"
  if [[ -n "${FU_AFTER_JOB:-}" ]]; then
    [[ "$FU_AFTER_JOB" =~ ^[1-9][0-9]*$ ]] || exit 2
    deps=(--dependency="afterok:$FU_AFTER_JOB" --kill-on-invalid-dep=yes)
  else
    required+=("$FU_GWAS_DIR/gwas.csv")
  fi
fi
for f in "${required[@]}"; do
  [[ -s "$f" ]] || { echo "Missing input $f. See $rel/FOLLOWUP_GUIDE.md" >&2; exit 1; }
done
workers=${FU_WORKERS:-96}
limit=${FU_PARALLEL:-10}
[[ "$workers" =~ ^[1-9][0-9]*$ && "$limit" =~ ^[1-9][0-9]*$ ]] ||
  { echo 'FU_WORKERS and FU_PARALLEL must be positive integers' >&2; exit 2; }
if (( limit > workers )); then limit=$workers; fi
mkdir -p "$logs"
exec 9>"$out/.submit.lock"
flock -n 9 || { echo 'Submission already in progress' >&2; exit 1; }
jobs=$(running)
if [[ -n "$jobs" ]]; then
  printf 'Follow-up jobs already active\n%s\n' "$jobs" >&2
  exit 1
fi
queue=(--parsable --account="${SLURM_ACCOUNT:-pi-dfreedman}" --partition=caslake --qos=caslake
       --cpus-per-task=1 --time=23:00:00 --chdir="$project" --export=ALL)
submit_phase() {
  local phase=$1 reply id
  shift
  reply=$(sbatch "${queue[@]}" --job-name="$prefix$phase" --output="$logs/${phase}_%A_%a.log" \
          "$@" "$launcher" worker "$mode" "$project" "$phase") || return 1
  id=$(printf '%s\n' "$reply" | awk -F';' '$1 ~ /^[0-9]+$/ {n=$1} END {print n}')
  [[ -n "$id" ]] || { echo "Unrecognized sbatch response $reply" >&2; return 1; }
  printf '%s %s\n' "$phase" "$id" >&2
  printf '%s %s\n' "$phase" "$id" >> "$out/latest_jobs.txt"
  printf '%s' "$id"
}
: > "$out/latest_jobs.txt"
first=$(submit_phase prepare --mem=24G "${deps[@]}")
extract=$(submit_phase extract --mem=24G --dependency="afterok:$first" --kill-on-invalid-dep=yes --array="1-$workers%$limit")
summary=$(submit_phase summarize --mem=40G --dependency="afterok:$extract" --kill-on-invalid-dep=yes --array=1-2)
verify=$(submit_phase verify --mem=8G --dependency="afterok:$summary" --kill-on-invalid-dep=yes)
printf 'Verification job %s. Check with bash job/slider_followup.sh status %s\n' "$verify" "$mode"
