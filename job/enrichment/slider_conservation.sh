#!/usr/bin/env bash
#SBATCH --job-name=sld_phastcons
#SBATCH --account=pi-dfreedman
#SBATCH --partition=caslake
#SBATCH --qos=caslake
#SBATCH --time=00:30:00
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH --output=slider_conservation_%j.log
# Submit with sbatch job/enrichment/slider_conservation.sh from susie_mix.
set -eo pipefail
umask 077
cd "${SLURM_SUBMIT_DIR:?Submit from the susie_mix project root}"
sha256sum --quiet -c script/analysis/slider/conservation_SHA256SUMS.txt
module load R/4.2.0
lib=data/slider_enrichment_coloc/environment/gwas_R42/library.path
if [[ -s "$lib" ]]; then export R_LIBS_USER="$(head -n 1 "$lib")"; fi
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
out="enrichment/comparison/conservation_8f79c76c_rcc_${SLURM_JOB_ID:?Missing Slurm job ID}"
Rscript --vanilla script/analysis/slider/conservation.R "$out" full
printf 'Complete CS estimates in %s/%s/estimates.csv\n' "$PWD" "$out"
