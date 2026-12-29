#!/bin/bash
#SBATCH --job-name=case_inputs
#SBATCH --account=pi-dfreedman
#SBATCH --partition=caslake
#SBATCH --time=01:15:00
#SBATCH --mem=24G
#SBATCH --cpus-per-task=1
#SBATCH --output=case_inputs_05/run_%j.log
set -euo pipefail
umask 077
cd "${SLURM_SUBMIT_DIR:?Submit from the susie_mix root}"
test -r case_inputs_05/SHA256SUMS || { echo 'Extract case_inputs_05.zip at the project root before submission.' >&2; exit 1; }
sha256sum --quiet -c case_inputs_05/SHA256SUMS
for f in slider_fit_npmle_unimod/current/manifest.rds slider_fit_npmle_unimod/runtime/scan/{scan_core,fit_helpers}.R; do
  test -r "$f" || { echo "Missing deployed input $f. Submit from the original susie_mix root." >&2; exit 1; }
done
module load R/4.2.0
unset R_LIBS
export R_LIBS_USER="$HOME/R/frozen_slider_001_R42"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
export SCAN_JOB_MEMORY_MIB=24576 SCAN_PLINK_MEMORY_MIB=18432
if [[ ! ${SLURM_MEM_PER_NODE:-} =~ ^[0-9]+$ ]] || (( SLURM_MEM_PER_NODE < SCAN_JOB_MEMORY_MIB )); then
  echo "Expected at least 24576 MiB per node. Received ${SLURM_MEM_PER_NODE:-unset}." >&2
  exit 1
fi
export TMPDIR="${SLURM_TMPDIR:-${TMPDIR:-/tmp}}"
Rscript --vanilla case_inputs_05/test.R
Rscript --vanilla case_inputs_05/export.R
out="summary/analysis/case_inputs_05_${SLURM_JOB_ID:?}"
test -f "$out/COMPLETE"
(cd "$out" && sha256sum *.csv COMPLETE > SHA256SUMS && sha256sum --quiet -c SHA256SUMS)
echo "Private plotting inputs under $out. Keep inside the approved GTEx environment."

