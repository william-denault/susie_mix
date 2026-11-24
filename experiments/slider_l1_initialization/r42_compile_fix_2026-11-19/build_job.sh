#!/usr/bin/env bash
set -euo pipefail
module load R/4.2.0
module load gsl
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 BLIS_NUM_THREADS=1
unset R_LIBS R_LIBS_USER
export R_LIBS_USER=/nonexistent/initialization_scan_private_library
# Both paths are explicit sbatch arguments; no dependence on the spool location.
exec python3 "$2/repair.py" job --key "$3"
