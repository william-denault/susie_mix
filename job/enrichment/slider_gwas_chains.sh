#!/usr/bin/env bash
# One-time local cache import. This command never submits a job.
set -eo pipefail
umask 077
cd "$(dirname -- "${BASH_SOURCE[0]}")/../.."
app=script/analysis/slider/gwas_chains
sha256sum --quiet -c "$app/SHA256SUMS.txt"
if [[ -z ${GWAS_PYTHON:-} ]]; then
  if type module >/dev/null 2>&1; then module load python/3.11.9 >&2; fi
  GWAS_PYTHON=python3
fi
export PYTHONUTF8=1
"$GWAS_PYTHON" -B -c 'import sys;sys.exit(0 if sys.version_info >= (3,9) else "Set GWAS_PYTHON to Python 3.9+")'
exec "$GWAS_PYTHON" -B "$app/install.py" "$@"
