#!/bin/bash
set -euo pipefail
cd -- "$(dirname -- "${BASH_SOURCE[0]}")"
sha256sum -c SHA256SUMS
mkdir -p logs
sbatch --parsable --exclude=midway2-0003,midway2-0011 \
  --output="$PWD/logs/setup_%j.out" --error="$PWD/logs/setup_%j.err" \
  "$PWD/setup_job" "$PWD"
