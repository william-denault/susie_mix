#!/usr/bin/env bash
#SBATCH --job-name=s40_npmle
#SBATCH --account=pi-dfreedman
#SBATCH --partition=caslake
#SBATCH --time=12:00:00
#SBATCH --cpus-per-task=1
#SBATCH --mem=24G
#SBATCH --output=s40_npmle/s40_%j.log

# Submit from susie_mix with sbatch s40_npmle/run.sh.
set -eo pipefail
umask 077
cd "$SLURM_SUBMIT_DIR"
sha256sum --quiet -c s40_npmle/SHA256SUMS
module load R/4.2.0
module load gsl
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
if [[ -n "$SLURM_TMPDIR" ]]; then export TMPDIR="$SLURM_TMPDIR"; fi
Rscript --vanilla s40_npmle/export_s40_npmle.R
Rscript --vanilla s40_npmle/08_s40_npmle.R
out=output/figure_manuscript/s40_npmle
tar -czf "$out/s40_results.tar.gz" -C "$out" slider_lead_effects_npmle.rds lead_direction.pdf sign_counts.csv figure_source.txt manuscript_counts.txt
echo "Sync $out/s40_results.tar.gz"
ls -lh "$out/s40_results.tar.gz" "$out/lead_direction.pdf"
