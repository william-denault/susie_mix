#!/usr/bin/env bash
set -euo pipefail
scan_home=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)
project="${SUSIE_MIX_PROJECT_DIR:-$(dirname -- "$scan_home")}"
exec python3 "$scan_home/runtime/scan/submit.py" "${1:-start}" --project "$project"
