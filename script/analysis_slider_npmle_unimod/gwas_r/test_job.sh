#!/usr/bin/env bash
# Run from the project root. Every module, R and Slurm command is simulated.
set -euo pipefail
rel=script/analysis_slider_npmle_unimod
mkdir -p tmp
temp=$(mktemp -d tmp/gwas-r.XXXXXXXX)
mkdir -p "$temp/job" "$temp/$rel/gwas_r" "$temp/results_slide_prior_smooth_em_2026-11-19/environment"
cp job/slider_gwas_r.sh "$temp/job/"
cd "$temp"
export USER=test GWAS_PYTHON=true
unset GWAS_R_LIBRARY SLIDER_R_LIBRARY GWAS_RUN FU_INPUT
work="$PWD/data/slider_enrichment_coloc/environment/gwas_R42"
marker=results_slide_prior_smooth_em_2026-11-19/environment/library.path
echo 'printf "%s\n" "$* $GWAS_R_LIBRARY" >> launched' > job/slider_gwas.sh
printf 'pkg1.tar.gz\npkg2.tar.gz\n' > "$rel/gwas_r/install_order.txt"
sha256sum job/slider_gwas.sh > "$rel/FOLLOWUP_SHA256SUMS.txt"
sha256sum job/slider_gwas_r.sh "$rel/gwas_r/install_order.txt" > "$rel/gwas_r/SHA256SUMS.txt"
module() { echo "$*" >> modules; }
squeue() { if [[ -f busy ]]; then echo '56 sldgw_ld RUNNING'; fi; }
sbatch() { echo "$*" >> submitted; echo "Submitted"; echo "720;midway"; }
flock() { return 0; }
gsl-config() { echo 'mock GSL'; }
Rscript() {
  echo "$R_LIBS_USER $*" >> probes
  if [[ $2 == */test_finemap_gwas.R ]]; then [[ ! -e bad_smoke ]]; return; fi
  [[ -e "$R_LIBS_USER/susieR" ]]
}
R() {
  [[ "$1 $2" == "CMD INSTALL" && $R_LIBS_USER == "$PWD/data/slider_enrichment_coloc/environment/gwas_R42/build-"*"/library" ]] || return 1
  echo "${5##*/}" >> builds
  if [[ -f bad_build ]]; then return 1; fi
  if [[ "$5" == */pkg2.tar.gz ]]; then touch "$R_LIBS_USER/susieR"; fi
}
export -f module squeue sbatch flock gsl-config Rscript R
job=job/slider_gwas_r.sh
mkdir smooth
touch smooth/susieR
echo "$PWD/smooth" > "$marker"
bash "$job" check > log
[[ ! -e submitted && ! -e builds ]]
touch busy
if bash "$job" submit both >>log 2>&1; then exit 1; fi
[[ ! -e submitted ]]
mv busy idle
bash "$job" submit both >>log
[[ $(<"$work/latest_job") == 720 ]]
grep -q 'worker .* both$' submitted
SLURM_JOB_ID=720 bash "$job" worker "$PWD" both >>log
[[ $(<launched) == "submit both $PWD/smooth" && ! -e builds ]]
grep -q test_finemap_gwas.R probes
mv smooth/susieR smooth/expired
SLURM_JOB_ID=721 bash "$job" worker "$PWD" setup >>log
[[ $(<"$work/library.path") == "$work/build-721/library" ]]
[[ $(<builds) == $'pkg1.tar.gz\npkg2.tar.gz' && $(wc -l < launched) -eq 1 ]]
SLURM_JOB_ID=722 bash "$job" worker "$PWD" coloc >>log
[[ $(tail -n 1 launched) == "submit coloc $work/build-721/library" && $(wc -l < builds) -eq 2 ]]
touch bad_smoke
if SLURM_JOB_ID=723 bash "$job" worker "$PWD" both >>log 2>&1; then exit 1; fi
touch bad_build
if SLURM_JOB_ID=724 bash "$job" worker "$PWD" both >>log 2>&1; then exit 1; fi
[[ $(wc -l < launched) -eq 2 && $(<"$work/library.path") == "$work/build-721/library" ]]
echo "PASS setup queue, library reuse, private build, failed build and failed synthetic fit"
