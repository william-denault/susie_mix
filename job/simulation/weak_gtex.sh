#!/usr/bin/env bash
# Extracted as weak_gtex/run.sh. Invoke from the susie_mix root.
set -eo pipefail
umask 077
here="$(cd "$(dirname "$0")" && pwd)"
if [[ "${1:-}" == "--bundle" ]]; then
  # Slurm executes a spool copy of this launcher on compute nodes.
  here="$2"
  shift 2
fi
if [[ ! -f "$here/run.R" ]]; then here="$PWD/script/simulation/weak_gtex"; fi
if [[ ! -f "$here/run.R" || ! -f slider_fit_npmle_unimod/runtime/scan/fit_helpers.R ]]; then
  echo 'Run from the susie_mix project root with the original scan runtime available.' >&2
  exit 1
fi
if [[ -f "$here/SHA256SUMS" ]]; then (cd "$here" && sha256sum --quiet -c SHA256SUMS); fi
module load R/4.2.0
module load gsl
unset R_LIBS
export R_LIBS_USER=/nonexistent/weak_gtex_library
export OMP_NUM_THREADS=1 OMP_THREAD_LIMIT=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 BLIS_NUM_THREADS=1 RCPP_PARALLEL_NUM_THREADS=1
if [[ -n "${SLURM_TMPDIR:-}" ]]; then export TMPDIR="$SLURM_TMPDIR"; fi
exec Rscript --vanilla "$here/run.R" "$@"
