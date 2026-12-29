#!/bin/bash
#SBATCH --job-name=kank3_add
#SBATCH --account=pi-dfreedman
#SBATCH --partition=caslake
#SBATCH --time=00:45:00
#SBATCH --mem=24G
#SBATCH --cpus-per-task=1
#SBATCH --output=kank3_additive/run_%j.log
#SBATCH --error=kank3_additive/run_%j.log

set -euo pipefail
umask 077
cd "${SLURM_SUBMIT_DIR:?Run sbatch from the susie_mix root}"
sha256sum --quiet -c kank3_additive/SHA256SUMS
module load R/4.2.0
module load gsl
unset R_LIBS
export R_LIBS_USER="$HOME/R/frozen_slider_001_R42"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 BLIS_NUM_THREADS=1
export SCAN_JOB_MEMORY_MIB=24576 SCAN_PLINK_MEMORY_MIB=18432
export TMPDIR="${SLURM_TMPDIR:-${TMPDIR:-/tmp}}"

Rscript --vanilla kank3_additive/refit.R
python3 kank3_additive/pack.py "summary/analysis/kank3_additive_${SLURM_JOB_ID}"
