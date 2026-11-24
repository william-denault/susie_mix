#!/bin/bash
set -euo pipefail
if [ "$#" -ne 1 ]; then
    echo 'Usage: bash start.sh plan|apply' >&2
    exit 2
fi
case "$1" in plan|apply) ;; *) echo 'Use plan or apply.' >&2; exit 2 ;; esac
bundle=$(cd "$(dirname "$0")" && pwd -P)
cd "$bundle"
sha256sum -c SHA256SUMS >/dev/null
mkdir -p logs
sbatch --parsable --exclude=midway2-0003,midway2-0011 \
    --output="$bundle/logs/$1_%j.out" --error="$bundle/logs/$1_%j.err" \
    "$bundle/cleanup_job" "$bundle" "$1"
