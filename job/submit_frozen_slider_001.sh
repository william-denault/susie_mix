#!/bin/bash
# New run: bash job/submit_frozen_slider_001.sh
# Resume:  bash job/submit_frozen_slider_001.sh /absolute/printed/output/directory
set -euo pipefail
project_dir="${SUSIE_MIX_PROJECT_DIR:-/project2/mstephens/wdenault/susie_mix}"
project_dir=$(realpath "$project_dir")
if (( $# > 1 )); then printf 'Usage: %s [OUTPUT_DIR_TO_RESUME]\n' "$0" >&2; exit 1; fi
if [[ ! -r "$project_dir/script/analysis_slider_em/frozen_refit_001/run.R" ]]; then
  printf 'Bundle is not installed under %s\n' "$project_dir" >&2; exit 1
fi
parent="$project_dir/summary_slider_em/frozen_refit_001"
mkdir -p "$parent"
if (( $# )); then
  out=$(realpath "$1")
  [[ -d "$out" ]] || { printf 'Missing resume directory: %s\n' "$out" >&2; exit 1; }
else
  out=$(mktemp -d "$parent/run_$(date -u +%Y%m%d_%H%M%S)_XXXXXX")
fi
case "$out/" in
  "$parent/"*) ;;
  *) printf 'Output must be inside %s\n' "$parent" >&2; exit 1 ;;
esac
# Command-line resource options override inherited SBATCH_* account preferences.
job_id=$(sbatch --parsable --account=pi-dfreedman --partition=caslake --qos=caslake \
  --nodes=1 --ntasks=1 --cpus-per-task=1 --mem=40G --time=23:00:00 \
  --chdir="$project_dir" --output="$out/slurm_%j.out" --error="$out/slurm_%j.err" \
  --export=ALL "$project_dir/job/refit_frozen_slider_001" "$out")
job_number="${job_id%%;*}"
printf 'Submitted job: %s\nAccount: pi-dfreedman\nOutput directory: %s\n' "$job_id" "$out"
printf 'Resume after failure/timeout:\n  bash %q %q\n' "$project_dir/job/submit_frozen_slider_001.sh" "$out"
printf 'job_id=%s\noutput=%s\naccount=pi-dfreedman\n' "$job_id" "$out" > "$out/submission_${job_number}.txt"
