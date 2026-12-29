#!/bin/bash
#SBATCH --job-name=itg_export
#SBATCH --account=pi-dfreedman
#SBATCH --partition=caslake
#SBATCH --time=00:30:00
#SBATCH --mem=24G
#SBATCH --cpus-per-task=1
#SBATCH --output=itg_export/run_%j.log
set -euo pipefail
umask 077
cd "${SLURM_SUBMIT_DIR:?Submit from the susie_mix root}"
sha256sum --quiet -c itg_export/SHA256SUMS
module load R/4.2.0
unset R_LIBS
export R_LIBS_USER="$HOME/R/frozen_slider_001_R42"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
export SCAN_JOB_MEMORY_MIB=24576 SCAN_PLINK_MEMORY_MIB=18432
export TMPDIR="${SLURM_TMPDIR:-${TMPDIR:-/tmp}}"
Rscript --vanilla itg_export/export.R
out="summary/analysis/itg_export_${SLURM_JOB_ID:?}"
test -f "$out/COMPLETE"
echo "Sync $out"
