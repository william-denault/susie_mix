#!/bin/bash
#SBATCH --job-name=slider_direction
#SBATCH --account=pi-dfreedman
#SBATCH --partition=caslake
#SBATCH --qos=caslake
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=04:00:00
#SBATCH --array=1-50%8
#SBATCH --output=direction_%A_%a.log
# Run sbatch from the project root. Each task writes one independent block.
set -eo pipefail
cd "${SLURM_SUBMIT_DIR:-$PWD}"
module load R/4.2.0
module load gsl
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 BLIS_NUM_THREADS=1
export OMP_THREAD_LIMIT=1 RCPP_PARALLEL_NUM_THREADS=1
libfile=results_slide_prior_smooth_em_2026-11-19/environment/library.path
lib=${SLIDER_R_LIBRARY:-}
if [[ -z "$lib" && -f "$libfile" ]]; then lib=$(head -n 1 "$libfile"); fi
if [[ -z "$lib" && -d "$HOME/R/frozen_slider_001_R42" ]]; then lib="$HOME/R/frozen_slider_001_R42"; fi
if [[ -n "$lib" ]]; then export R_LIBS_USER="$lib${R_LIBS_USER:+:$R_LIBS_USER}"; fi
Rscript --vanilla -e 'stopifnot(as.character(packageVersion("susieRSlidePrior")) == "0.3.0")'
case "${1:-run}" in
  test) Rscript --vanilla script/sim/tests/test_slider_direction_stress.R ;;
  run) Rscript --vanilla script/sim/slider_direction_stress.R full ;;
  collect) Rscript --vanilla script/sim/slider_direction_stress.R full --collect ;;
  *) echo "Expected run, test or collect" >&2; exit 2 ;;
esac
