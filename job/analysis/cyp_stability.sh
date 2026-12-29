#!/bin/bash
#SBATCH --job-name=cyp_stability
#SBATCH --account=pi-dfreedman
#SBATCH --partition=caslake
#SBATCH --time=08:00:00
#SBATCH --mem=24G
#SBATCH --cpus-per-task=1
#SBATCH --output=cyp_stability_v1/run_%j.log
#SBATCH --error=cyp_stability_v1/run_%j.log
set -euo pipefail
umask 077
cd "${SLURM_SUBMIT_DIR:?Submit from the susie_mix root}"
sha256sum --quiet -c cyp_stability_v1/SHA256SUMS
module load R/4.2.0
module load gsl
unset R_LIBS
export R_LIBS_USER="$HOME/R/frozen_slider_001_R42"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 BLIS_NUM_THREADS=1
export SCAN_JOB_MEMORY_MIB=24576 SCAN_PLINK_MEMORY_MIB=18432
export TMPDIR="${SLURM_TMPDIR:-${TMPDIR:-/tmp}}"
Rscript --vanilla cyp_stability_v1/run.R
python3 cyp_stability_v1/pack.py "summary/analysis/cyp_stability_v1_${SLURM_JOB_ID}"
