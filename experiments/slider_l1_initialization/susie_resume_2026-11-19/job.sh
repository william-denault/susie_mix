#!/usr/bin/env bash
set -euo pipefail
module load R/4.2.0
module load gsl
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 BLIS_NUM_THREADS=1
export OMP_THREAD_LIMIT=1 RCPP_PARALLEL_NUM_THREADS=1
unset R_LIBS R_LIBS_USER
export R_LIBS_USER=/nonexistent/initialization_scan_private_library
code=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)
exec python3 "$code/runtime.py" job --root "$1" --key "$2"
