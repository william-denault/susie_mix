#!/bin/bash
#SBATCH --job-name=case_inputs
#SBATCH --account=pi-dfreedman
#SBATCH --partition=caslake
#SBATCH --time=01:15:00
#SBATCH --mem=32G
#SBATCH --cpus-per-task=1
#SBATCH --output=case_inputs_03/run_%j.log
set -euo pipefail
umask 077
cd "${SLURM_SUBMIT_DIR:?Submit from the susie_mix root}"
sha256sum --quiet -c case_inputs_03/SHA256SUMS
module load R/4.2.0
unset R_LIBS
export R_LIBS_USER="$HOME/R/frozen_slider_001_R42"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
export SCAN_JOB_MEMORY_MIB=32768 SCAN_PLINK_MEMORY_MIB=18432
export TMPDIR="${SLURM_TMPDIR:-${TMPDIR:-/tmp}}"
Rscript --vanilla case_inputs_03/test.R
Rscript --vanilla case_inputs_03/export.R
out="summary/analysis/case_inputs_03_${SLURM_JOB_ID:?}"
test -f "$out/COMPLETE"
(cd "$out" && sha256sum *.csv COMPLETE > SHA256SUMS && sha256sum --quiet -c SHA256SUMS)
echo "Private plotting inputs under $out. Keep inside the approved GTEx environment."

