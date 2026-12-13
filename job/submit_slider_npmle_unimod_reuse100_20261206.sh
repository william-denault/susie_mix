#!/usr/bin/env bash
set -euo pipefail
project="${SUSIE_MIX_PROJECT_DIR:-/project2/mstephens/wdenault/susie_mix}"
exec python3 "$project/script/analysis_slider_npmle_unimod_reuse100_20261206/scan/submit.py" "${1:-start}" --project "$project"
