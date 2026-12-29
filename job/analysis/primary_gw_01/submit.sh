#!/bin/bash
# Run from the Midway susie_mix root. Do not submit this dispatcher with sbatch.
set -euo pipefail
umask 077
[[ -r primary_gw_01/SHA256SUMS ]] || {
    echo 'Run in the susie_mix root after extracting primary_gw_01.zip.' >&2
    exit 1
}
sha256sum --quiet -c primary_gw_01/SHA256SUMS
exec python3 -B primary_gw_01/launch.py "$@"
