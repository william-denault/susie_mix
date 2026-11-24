#!/usr/bin/env bash
set -euo pipefail
module load R/4.2.0
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 BLIS_NUM_THREADS=1
export OMP_THREAD_LIMIT=1 RCPP_PARALLEL_NUM_THREADS=1
# Use the module's data.table, not a user's mixed-cluster R library.
unset R_LIBS R_LIBS_USER
export R_LIBS_USER=/nonexistent/initialization_scan_private_library
scan_root=$1
scan_key=$2
scan_kind=$3
exec python3 "$scan_root/code/runtime.py" job --root "$scan_root" --key "$scan_key" --kind "$scan_kind"
