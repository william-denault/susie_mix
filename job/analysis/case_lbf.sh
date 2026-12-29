#!/usr/bin/env bash
#SBATCH --job-name=case_lbf
#SBATCH --account=pi-dfreedman
#SBATCH --partition=caslake
#SBATCH --time=02:00:00
#SBATCH --cpus-per-task=1
#SBATCH --mem=16G
#SBATCH --output=case_lbf/lbf_%j.log
set -eo pipefail
umask 077
cd "${SLURM_SUBMIT_DIR:?}"
if [[ -f case_lbf/SHA256SUMS ]]; then sha256sum --quiet -c case_lbf/SHA256SUMS; fi
module load R/4.2.0
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
Rscript --vanilla case_lbf/export.R
out="summary/analysis/case_lbf_${SLURM_JOB_ID:?}"
test -f "$out/COMPLETE"
echo "Sync the directory $out"
