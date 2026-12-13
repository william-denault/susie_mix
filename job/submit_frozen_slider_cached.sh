#!/bin/bash
# New run: bash job/submit_frozen_slider_cached.sh
# Resume:  bash job/submit_frozen_slider_cached.sh /absolute/printed/output
set -euo pipefail
project_dir="${SUSIE_MIX_PROJECT_DIR:-/project2/mstephens/wdenault/susie_mix}"
project_dir=$(realpath "$project_dir")
if (( $# > 1 )); then printf 'Usage: %s [OUTPUT_DIR_TO_RESUME]\n' "$0" >&2; exit 1; fi
[[ -r "$project_dir/script/analysis_slider_em/frozen_refit_cached/run.R" ]] || { printf 'Bundle not installed\n' >&2; exit 1; }
parent="$project_dir/summary_slider_em/frozen_refit_cached"
mkdir -p "$parent"
if (( $# )); then
  out=$(realpath "$1")
  [[ -d "$out" ]] || { printf 'Missing resume directory\n' >&2; exit 1; }
else
  out=$(mktemp -d "$parent/run_$(date -u +%Y%m%d_%H%M%S)_XXXXXX")
fi
case "$out/" in
  "$parent/"*) ;;
  *) printf 'Output must be inside %s\n' "$parent" >&2; exit 1 ;;
esac
job_id=$(sbatch --parsable --account=pi-dfreedman --partition=caslake --qos=caslake \
  --nodes=1 --ntasks=1 --cpus-per-task=1 --mem=40G --time=23:00:00 \
  --chdir="$project_dir" --output="$out/slurm_%j.out" --error="$out/slurm_%j.err" \
  --export=ALL "$project_dir/job/refit_frozen_slider_cached" "$out")
job_number="${job_id%%;*}"
printf 'Submitted job: %s\nAccount: pi-dfreedman\nOutput directory: %s\n' "$job_id" "$out"
printf 'Resume:\n  bash %q %q\n' "$project_dir/job/submit_frozen_slider_cached.sh" "$out"
printf 'job_id=%s\noutput=%s\naccount=pi-dfreedman\n' "$job_id" "$out" > "$out/submission_${job_number}.txt"
