#!/usr/bin/env bash
# Run from susie_mix. All sbatch workers run immutable, private copies.
set -eo pipefail
umask 077
if [[ ${1:-} == worker ]]; then
  cd "${2:?Missing project}"
  shift 2
  set -- worker "$@"
else
  cd "$(dirname -- "${BASH_SOURCE[0]}")/../.."
fi
work=script/analysis/slider/gwas_coloc
export PYTHONDONTWRITEBYTECODE=1 PYTHONUTF8=1
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 BLIS_NUM_THREADS=1
unset R_LIBS
if [[ -z ${SSL_CERT_FILE:-} && -s /etc/pki/tls/certs/ca-bundle.crt ]]; then
  export SSL_CERT_FILE=/etc/pki/tls/certs/ca-bundle.crt
fi
if [[ -z ${GWAS_PYTHON:-} ]]; then
  if type module >/dev/null 2>&1; then module load python/3.11.9 >&2; fi
  GWAS_PYTHON=$(python3 -c 'import sys;print(sys.executable)')
fi
export GWAS_PYTHON
"$GWAS_PYTHON" -c 'import sys,ssl;sys.exit(0 if sys.version_info >= (3,9) else "Set GWAS_PYTHON to Python 3.9+")'
export PANEL_GWAS_CODE="$PWD/$work/engine"
if [[ ${1:-} != status ]]; then sha256sum --quiet -c "$work/SHA256SUMS.txt"; fi
if [[ ${1:-} == worker ]]; then
  export TMPDIR="${SLURM_TMPDIR:-${TMPDIR:-/tmp}}"
  if type module >/dev/null 2>&1; then
    module load R/4.2.0 >&2
    module load gsl >&2
  fi
  marker="${FU_INPUT:-data/slider_enrichment_coloc}/environment/gwas_R42/library.path"
  if [[ -z ${GWAS_R_LIBRARY:-} && -s "$marker" ]]; then GWAS_R_LIBRARY=$(head -n 1 "$marker"); fi
  if [[ -n ${GWAS_R_LIBRARY:-} ]]; then export R_LIBS_USER="$GWAS_R_LIBRARY"; fi
fi
exec "$GWAS_PYTHON" -u "$work/workflow.py" "$@"
