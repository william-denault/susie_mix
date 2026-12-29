#!/bin/bash
#SBATCH --job-name=primary_refit
#SBATCH --account=pi-dfreedman
#SBATCH --partition=caslake
#SBATCH --time=04:00:00
#SBATCH --mem=24G
#SBATCH --cpus-per-task=1
#SBATCH --output=primary_refit/run_%j.log
#SBATCH --error=primary_refit/run_%j.log

set -euo pipefail
umask 077
cd "${SLURM_SUBMIT_DIR:?Submit from the susie_mix root}"
sha256sum --quiet -c primary_refit/SHA256SUMS
module load R/4.2.0
module load gsl
unset R_LIBS
export R_LIBS_USER="$HOME/R/frozen_slider_001_R42"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 BLIS_NUM_THREADS=1
export SCAN_JOB_MEMORY_MIB=24576 SCAN_PLINK_MEMORY_MIB=18432
export TMPDIR="${SLURM_TMPDIR:-${TMPDIR:-/tmp}}"
mode="${1:-main}"
Rscript --vanilla primary_refit/run.R "$@"
python3 primary_refit/pack.py "summary/analysis/primary_refit_${mode}_${SLURM_JOB_ID}"
