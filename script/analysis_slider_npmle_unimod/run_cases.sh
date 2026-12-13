#!/usr/bin/env bash
# Postprocessing only. Slurm executes a spool copy, so workers receive the project path.
set -eo pipefail
rel=script/analysis_slider_npmle_unimod
if [[ ${1:-} == worker ]]; then
  project=${2:?missing project}
  phase=${3:?missing phase}
  cd "$project"
  sha256sum --quiet -c "$rel/CASE_SHA256SUMS.txt"
  module load R/4.2.0
  module load gsl
  unset R_LIBS
  export R_LIBS_USER=/nonexistent/slider_fixed_prior_library
  export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 BLIS_NUM_THREADS=1
  export SCAN_JOB_MEMORY_MIB=24576 SCAN_PLINK_MEMORY_MIB=18432
  export TMPDIR="${SLURM_TMPDIR:-${TMPDIR:-/tmp}}"
  umask 077
  exec Rscript --vanilla "$rel/case_pipeline.R" "$project" "$phase" \
       "${SLURM_ARRAY_TASK_ID:-1}" "${SLURM_ARRAY_TASK_COUNT:-1}"
fi
set -u
project=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/../.." && pwd)
cd "$project"
launcher="$project/$rel/run_cases.sh"
home="$project/slider_fit_npmle_unimod"
out="$home/summaries/slider_case_studies"
logs="$out/logs"
if [[ ${1:-status} == check ]]; then
  exec sha256sum -c "$rel/CASE_SHA256SUMS.txt"
fi
jobs=$(squeue -h -u "$USER" -o '%i %j %T %M %R' | awk '$2 ~ /^sldcase_(prepare|extract|render|verify)$/')
case ${1:-status} in
  status)
    printf '%s\n' "${jobs:-No case jobs in squeue. Review the latest verification log.}"
    if [[ -d "$out/cache" ]]; then
      printf 'Saved blocks (including previous attempts): '
      find "$out/cache" -maxdepth 1 -type f -name 'block_*.rds' -printf . | wc -c
    fi
    if [[ -s "$out/latest_jobs.txt" ]]; then
      cat "$out/latest_jobs.txt"
      while read -r phase id; do
        for f in "$logs/${phase}_${id}_"*.log; do
          [[ -f "$f" ]] || continue
          printf '%s  ' "$(basename "$f")"
          tail -n 1 "$f"
        done
      done < "$out/latest_jobs.txt"
    fi
    if [[ -s "$out/run_summary.csv" ]]; then
      printf 'Last published counts (may predate any running jobs)\n'
      cat "$out/run_summary.csv"
    fi
    printf 'Logs: %s\n' "$logs"
    exit 0 ;;
  submit) ;;
  *) echo "Usage: bash $rel/run_cases.sh [check|submit|status]" >&2; exit 2 ;;
esac
if [[ -n "$jobs" ]]; then
  printf 'Case jobs already running or queued:\n%s\n' "$jobs" >&2
  exit 1
fi
sha256sum --quiet -c "$rel/CASE_SHA256SUMS.txt"
for f in "$home/current/"{manifest,SCAN_COMPLETE}.rds \
         "$home/summaries/"{npmle,unimodal}/{delta_summary,vs_susie1.0/agreement_summary}.rds; do
  [[ -s "$f" ]] || { echo "Missing summary or manifest: $f" >&2; exit 1; }
done
umask 077
mkdir -p "$logs"
exec 9>"$out/.submit.lock"
flock -n 9 || { echo "Another submission is in progress." >&2; exit 1; }
queue=(--parsable --account=pi-dfreedman --partition=caslake --qos=caslake
       --cpus-per-task=1 --mem=24G --time=23:00:00 --chdir="$project")
submit_phase() {
  local phase=$1 reply id
  shift
  reply=$(sbatch "${queue[@]}" --job-name="sldcase_$phase" \
          --output="$logs/${phase}_%A_%a.log" "$@" "$launcher" worker "$project" "$phase") ||
    { echo "$reply" >&2; return 1; }
  id=$(printf '%s\n' "$reply" | awk -F';' '$1 ~ /^[0-9]+$/ {n=$1} END {print n}')
  [[ -n "$id" ]] || { echo "Cannot parse sbatch reply: $reply" >&2; return 1; }
  printf '%s %s\n' "$phase" "$id" >&2
  if [[ $phase == prepare ]]; then
    printf '%s %s\n' "$phase" "$id" > "$out/latest_jobs.txt"
  else
    printf '%s %s\n' "$phase" "$id" >> "$out/latest_jobs.txt"
  fi
  printf '%s' "$id"
}
first=$(submit_phase prepare)
extract=$(submit_phase extract --dependency="afterok:$first" --kill-on-invalid-dep=yes --array=1-16%6)
render=$(submit_phase render --dependency="afterok:$extract" --kill-on-invalid-dep=yes --array=1-2)
verify=$(submit_phase verify --dependency="afterok:$render" --kill-on-invalid-dep=yes)
printf 'Progress: bash %s/run_cases.sh status\n' "$rel"
