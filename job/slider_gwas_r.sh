#!/usr/bin/env bash
# Standalone Midway3 prerequisite for both releases of slider_gwas.sh.
set -eo pipefail
umask 077
action=${1:-status}
if [[ "$action" == worker ]]; then
  cd "${2:?missing project}"
  mode=${3:?missing mode}
else
  cd "$(dirname -- "${BASH_SOURCE[0]}")/.."
  mode=${2:-both}
fi
project=$PWD
rel=script/analysis_slider_npmle_unimod
bundle=$project/$rel/gwas_r
export FU_INPUT="${FU_INPUT:-data/slider_enrichment_coloc}"
[[ "$FU_INPUT" == /* ]] || FU_INPUT="$project/$FU_INPUT"
work="$FU_INPUT/environment/gwas_R42"
plan="$FU_INPUT/runs/${GWAS_RUN:-starter_v1}/plan.rds"
if [[ "$action" == status ]]; then
  squeue -h -u "$USER" -o '%i %j %T %M %R' | awk '$2=="sldenv_r" || $2~/^sld(gw|fu)_/'
  if [[ -s "$work/latest_job" ]]; then
    id=$(<"$work/latest_job")
    echo "R setup $id  $work/setup_$id.log"
    if [[ -s "$work/setup_$id.log" ]]; then tail -n 35 "$work/setup_$id.log"; fi
  else
    echo "No R setup job recorded in $work"
  fi
  exit 0
fi
case "$action" in
  setup) mode=setup ;;
  check|worker|submit) ;;
  *) echo "Usage: bash job/slider_gwas_r.sh check|setup|status|submit [both|coloc|gwas]" >&2; exit 2 ;;
esac
[[ "$mode" == both || "$mode" == coloc || "$mode" == gwas || "$mode" == setup ]] || exit 2
sha256sum --quiet -c "$bundle/SHA256SUMS.txt"
sha256sum --quiet -c "$rel/FOLLOWUP_SHA256SUMS.txt"
if [[ "$action" == submit || "$action" == setup ]]; then
  mkdir -p "$work"
  exec 9>"$work/queue.lock"
  flock -n 9 || { echo "Another R setup submission is in progress" >&2; exit 1; }
  active=$(squeue -h -u "$USER" -o '%i %j %T %M %R' | awk '$2=="sldenv_r" || $2~/^sld(gw|fu)_/')
  if [[ -n "$active" ]]; then
    printf 'Existing Slider jobs. Check their status before retrying.\n%s\n' "$active" >&2
    exit 1
  fi
  reply=$(sbatch --parsable --job-name=sldenv_r --partition=caslake --qos=caslake \
    --account="${SLURM_ACCOUNT:-pi-dfreedman}" --time=02:00:00 --mem=16G --cpus-per-task=2 \
    --chdir="$project" --export=ALL --output="$work/setup_%j.log" \
    "$project/job/slider_gwas_r.sh" worker "$project" "$mode")
  id=$(awk -F';' '$1~/^[0-9]+$/ {id=$1} END {print id}' <<< "$reply")
  [[ -n "$id" ]] || { echo "Unexpected sbatch output $reply" >&2; exit 1; }
  printf '%s\n' "$id" > "$work/latest_job"
  echo "R setup job $id. See bash job/slider_gwas_r.sh status"
  exit 0
fi

if [[ "$action" == worker && "$mode" != setup ]]; then
  if [[ -z "${GWAS_PYTHON:-}" ]]; then
    module load python/3.11.9
    GWAS_PYTHON=$(python3 -c 'import sys; print(sys.executable)')
  fi
  export GWAS_PYTHON
  "$GWAS_PYTHON" -c 'import sys,ssl,gzip,zipfile; print(sys.executable, sys.version); sys.exit(0 if sys.version_info >= (3,9) else "Need Python 3.9+")'
fi
module load R/4.2.0
module load gsl
unset R_LIBS
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 BLIS_NUM_THREADS=1

# Every candidate gets a fresh R process, with the same library order as a GWAS worker.
probe() {
  echo "Trying GWAS_R_LIBRARY=$1"
  R_LIBS_USER="$1" Rscript --vanilla "$bundle/check.R" "$plan" || return 1
  if [[ "$action" == worker ]]; then
    R_LIBS_USER="$1" Rscript --vanilla "$rel/tests/test_finemap_gwas.R" || return 1
  fi
  export GWAS_R_LIBRARY="$1"
}
find_library() {
  local lib marker
  local -a libs=("${GWAS_R_LIBRARY:-}")
  for marker in "$work/library.path" results_slide_prior_smooth_em_2026-11-19/environment/library.path \
    experiments/slider_l1_initialization/run_susie_2026-11-19/environment/library.path; do
    if [[ -s "$marker" ]]; then libs+=("$(head -n 1 "$marker")"); fi
  done
  local userlib="$HOME/R/x86_64-pc-linux-gnu-library/4.2:$HOME/R/frozen_slider_001_R42"
  libs+=("${SLIDER_R_LIBRARY:-}" "/scratch/midway3/$USER/slider_prior_informed_midway3_packages_2026-11-17_baseline/r_library"
    "$project/workflows/slider_prior_informed_em/r_library"
    "$project/workflows/slider_online_015_025/r_library/susieR_0.16.6_R4.2:$userlib"
    "$userlib" "/nonexistent/slider_fixed_prior_library")
  for lib in "${libs[@]}"; do
    [[ -n "$lib" && ( -d "$lib" || "$lib" == *:* || "$lib" == /nonexistent/* ) ]] || continue
    if probe "$lib"; then return 0; fi
  done
  return 1
}
if ! find_library; then
  if [[ "$action" == check || -f "$plan" ]]; then
    echo "No compatible R library found. Check namespace errors and any frozen GWAS plan above." >&2
    exit 1
  fi
  build="$work/build-${SLURM_JOB_ID:?missing job ID}"
  mkdir "$build"
  mkdir "$build/library" "$build/tmp"
  (
    export R_LIBS_USER="$build/library" R_LIBS="$build/library" TMPDIR="$build/tmp"
    export R_MAKEVARS_USER="$build/Makevars.empty" MAKEFLAGS=-j2
    : > "$R_MAKEVARS_USER"
    gsl-config --version
    while IFS= read -r archive; do
      echo "Building $archive"
      log="$build/$archive.log"
      R CMD INSTALL --no-multiarch --library="$build/library" "$bundle/source/$archive" > "$log" 2>&1 ||
        { echo "Installation failed. See $log" >&2; tail -n 40 "$log" >&2; exit 1; }
    done < "$bundle/install_order.txt"
  )
  probe "$build/library"
fi
printf 'Validated GWAS_R_LIBRARY=%s\n' "$GWAS_R_LIBRARY"
if [[ "$action" == check ]]; then exit 0; fi
printf '%s\n' "$GWAS_R_LIBRARY" > "$work/library.path.$SLURM_JOB_ID"
mv "$work/library.path.$SLURM_JOB_ID" "$work/library.path"
if [[ "$mode" != setup ]]; then
  # Only GWAS workers consume GWAS_R_LIBRARY. The fixed-prior scan keeps its R environment.
  unset R_LIBS_USER
  bash job/slider_gwas.sh submit "$mode"
fi
