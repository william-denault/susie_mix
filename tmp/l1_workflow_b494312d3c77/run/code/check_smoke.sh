#!/usr/bin/env bash
set -euo pipefail
cd -- "$(dirname -- "${BASH_SOURCE[0]}")"
sha256sum -c SHA256SUMS >/dev/null
python3 runtime.py check
module load R/4.2.0
exec Rscript --vanilla check_smoke.R /project2/mstephens/wdenault/susie_mix/experiments/slider_l1_initialization/run_susie_2026-11-19
