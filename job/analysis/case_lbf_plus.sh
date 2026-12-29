#!/usr/bin/env bash
#SBATCH --job-name=case_lbf_plus
#SBATCH --account=pi-dfreedman
#SBATCH --partition=caslake
#SBATCH --time=00:45:00
#SBATCH --cpus-per-task=1
#SBATCH --mem=16G
#SBATCH --output=case_lbf_plus/lbf_%j.log
set -eo pipefail
umask 077
cd "${SLURM_SUBMIT_DIR:?}"
sha256sum --quiet -c case_lbf_plus/SHA256SUMS
module load R/4.2.0
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
Rscript --vanilla -e 'source("case_lbf_plus/export.R"); case_export("case_lbf_plus/targets.csv")'
out="summary/analysis/case_lbf_${SLURM_JOB_ID:?}"
test -f "$out/COMPLETE"
echo "Sync the directory $out"
