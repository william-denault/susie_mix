#!/usr/bin/env bash
# From project root: bash job/slider_gwas.sh submit both
set -eo pipefail
umask 077
rel=script/analysis_slider_npmle_unimod
action=${1:-status}
export PYTHONDONTWRITEBYTECODE=1
if [[ "$action" == worker ]]; then
  cd "${2:?missing project}"
  phase=${3:?missing GWAS phase}
  project="$PWD"
else
  project=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/.." && pwd)
  cd "$project"
fi
export FU_INPUT="${FU_INPUT:-data/slider_enrichment_coloc}"
[[ "$FU_INPUT" == /* ]] || FU_INPUT="$project/$FU_INPUT"
export GWAS_RUN="${GWAS_RUN:-starter_v1}"
export GWAS_TRAITS="${GWAS_TRAITS:-ad,crohn,platelet_count}"
export GWAS_CHROMS="${GWAS_CHROMS:-1,2,3,4,5,6,7,8,9,10,11,12,13,14,15,16,17,18,19,20,21,22}"
export GWAS_SHARDS="${GWAS_SHARDS:-1}"
[[ "$GWAS_RUN" =~ ^[A-Za-z0-9_][A-Za-z0-9_.-]*$ && "$GWAS_SHARDS" =~ ^[1-9][0-9]*$ &&
   "$GWAS_TRAITS" =~ ^[a-z0-9_]+(,[a-z0-9_]+)*$ && "$GWAS_CHROMS" =~ ^[1-9][0-9]?(,[1-9][0-9]?)*$ ]] ||
  { echo 'Invalid GWAS_RUN, GWAS_SHARDS, GWAS_TRAITS or GWAS_CHROMS' >&2; exit 2; }
IFS=, read -ra traits <<< "$GWAS_TRAITS"
IFS=, read -ra chroms <<< "$GWAS_CHROMS"
nt=${#traits[@]}
nc=${#chroms[@]}
run="$FU_INPUT/runs/$GWAS_RUN"
logs="$run/logs"

# The Midway3 system python3 may predate str.removeprefix. Select Python in
# the submitting shell so --export=ALL passes the same binary to every task.
probe_python() {
  local exe
  exe=$("$1" -c 'import sys
if sys.version_info < (3, 9):
    sys.exit("Found Python " + sys.version.split()[0] + ", need Python 3.9+")
import ssl, gzip, zipfile
print(sys.executable)') || return 1
  [[ -n "$exe" && -x "$exe" ]] || return 1
  export GWAS_PYTHON="$exe"
}
select_python() {
  local name
  if [[ -n "${GWAS_PYTHON:-}" ]]; then
    probe_python "$GWAS_PYTHON" && return 0
    echo "Cannot use GWAS_PYTHON=$GWAS_PYTHON. Set it to Python 3.9+ or unset GWAS_PYTHON for automatic selection." >&2
    return 1
  fi
  probe_python python3 2>/dev/null && return 0
  if type module >/dev/null 2>&1 && module load python/3.11.9 >&2; then
    probe_python python3 2>/dev/null && return 0
  fi
  for name in python3.11 python3.12 python3.13 python3.14 python3.10 python3.9 python; do
    probe_python "$name" 2>/dev/null && return 0
  done
  echo 'No usable Python 3.9+ found. Try module load python/3.11.9 or set GWAS_PYTHON to a compatible executable.' >&2
  return 1
}
case "$action" in
  submit|download|list|check)
    select_python
    py="$GWAS_PYTHON"
    printf 'GWAS Python: %s (%s)\n' "$py" "$("$py" --version)" >&2 ;;
  worker)
    if [[ "$phase" == stats || "$phase" == ld || ( "$phase" == prepare && "${FU_MPRA:-0}" == 1 ) ]]; then
      select_python
      py="$GWAS_PYTHON"
    fi ;;
esac
if [[ "$action" == worker ]]; then
  sha256sum --quiet -c "$rel/FOLLOWUP_SHA256SUMS.txt"
  export TMPDIR="${SLURM_TMPDIR:-${TMPDIR:-/tmp}}"
  export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 BLIS_NUM_THREADS=1
  case "$phase" in
    stats)
      "$py" "$rel/prepare_gwas_stats.py" --root "$FU_INPUT" --trait "${traits[SLURM_ARRAY_TASK_ID-1]}"
      exit ;;
    ld)
      "$py" "$rel/prepare_gwas_ld.py" --root "$FU_INPUT" --chrom "${chroms[SLURM_ARRAY_TASK_ID-1]}" \
         --plink "$(<"$run/plink.path")"
      exit ;;
    prepare|collect|fit)
      module load R/4.2.0
      module load gsl
      if [[ -n "${GWAS_R_LIBRARY:-}" ]]; then export R_LIBS_USER="$GWAS_R_LIBRARY"; fi ;;
    *) exit 2 ;;
  esac
  if [[ "$phase" == fit ]]; then
    for ((i=SLURM_ARRAY_TASK_ID-1; i<nt*nc*GWAS_SHARDS; i+=SLURM_ARRAY_TASK_COUNT)); do
      Rscript --vanilla "$rel/finemap_gwas.R" "$FU_INPUT" "$run" \
        "${traits[i%nt]}" "${chroms[(i/nt)%nc]}" "$((i/(nt*nc)+1))" "$GWAS_SHARDS"
    done
  else
    Rscript --vanilla "$rel/gwas_pipeline.R" "$phase" "$FU_INPUT" "$run"
    if [[ "$phase" == prepare && "${FU_MPRA:-0}" == 1 ]]; then
      "$py" "$rel/prepare_mpra.py" --root "$FU_INPUT"
    fi
  fi
  exit 0
fi

set -u
prefix="sldgw_"
running() {
  squeue -h -u "$USER" -o '%i %j %T %M %R' | awk -v prefix="$prefix" 'index($2, prefix) == 1'
}
case "$action" in
  status)
    running
    if [[ -s "$run/latest_jobs.txt" ]]; then cat "$run/latest_jobs.txt"; fi
    if [[ -s "$run/gwas_counts.csv" ]]; then cat "$run/gwas_counts.csv"; fi
    printf 'Logs in %s\n' "$logs"
    exit ;;
  list) "$py" "$rel/prepare_gwas_stats.py" --list; exit ;;
  check|download|submit) ;;
  *) echo "Usage: bash job/slider_gwas.sh [check|list|download|submit|status] [gwas|both|coloc]" >&2; exit 2 ;;
esac
mode=${2:-gwas}
[[ "$mode" == gwas || "$mode" == both || "$mode" == coloc ]] || exit 2
if [[ "$mode" == both || "$action" == download ]]; then
  export FU_MPRA="${FU_MPRA:-1}"
  [[ "$FU_MPRA" == 1 || "$FU_MPRA" == 0 ]] || exit 2
else
  export FU_MPRA=0
fi
sha256sum --quiet -c "$rel/FOLLOWUP_SHA256SUMS.txt"
available=$("$py" "$rel/prepare_gwas_stats.py" --list)
for trait in "${traits[@]}"; do
  if [[ "$trait" != t2d ]] && ! grep -Fxq "$trait" <<< "$available"; then
    echo "Unsupported trait $trait. See bash job/slider_gwas.sh list" >&2
    exit 2
  fi
done
for chr in "${chroms[@]}"; do (( chr <= 22 )) || exit 2; done
if [[ "$action" == check ]]; then
  echo "Code checksums, Python and GWAS trait selection passed ($GWAS_TRAITS). No jobs submitted."
  exit 0
fi
if [[ "$action" == download ]]; then
  if [[ "$FU_MPRA" == 1 ]]; then "$py" "$rel/prepare_mpra.py" --root "$FU_INPUT"; fi
  for trait in "${traits[@]}"; do
    "$py" "$rel/prepare_gwas_stats.py" --root "$FU_INPUT" --trait "$trait" --download-only
  done
  if [[ -z "${GWAS_LD_BFILE:-}" ]]; then
    for chr in "${chroms[@]}"; do
      "$py" "$rel/prepare_gwas_ld.py" --root "$FU_INPUT" --chrom "$chr" --download-only
    done
  fi
  exit
fi

for f in slider_fit_npmle_unimod/current/{manifest,SCAN_COMPLETE}.rds; do
  [[ -s "$f" ]] || { echo "Missing $f" >&2; exit 1; }
done
if [[ "$mode" == both ]]; then
  [[ -s "$FU_INPUT/annotations.csv" ]] || { echo "Missing annotations.csv" >&2; exit 1; }
  if [[ -s "$FU_INPUT/TRACK_SHA256SUMS.txt" ]]; then sha256sum --quiet -c "$FU_INPUT/TRACK_SHA256SUMS.txt"; fi
fi
parallel=${GWAS_PARALLEL:-6}
slots=${GWAS_SLOTS:-96}
[[ "$parallel" =~ ^[1-9][0-9]*$ && "$slots" =~ ^[1-9][0-9]*$ ]] || exit 2
total=$((nt*nc*GWAS_SHARDS))
if (( slots > total )); then slots=$total; fi
if (( parallel > slots )); then parallel=$slots; fi
mkdir -p "$logs"
exec 8>"$FU_INPUT/.submit.lock"
flock -n 8 || { echo "Concurrent submission" >&2; exit 1; }
active=$(running)
if [[ -n "$active" ]]; then echo "Existing GWAS jobs active" >&2; exit 1; fi
queue=(--parsable --account="${SLURM_ACCOUNT:-pi-dfreedman}" --partition=caslake --qos=caslake
       --cpus-per-task=1 --time=23:00:00 --chdir="$project" --export=ALL)
submit_phase() {
  local phase=$1 reply id
  shift
  reply=$(sbatch "${queue[@]}" --job-name="$prefix$phase" --output="$logs/${phase}_%A_%a.log" \
    "$@" "$project/job/slider_gwas.sh" worker "$project" "$phase") || return 1
  id=$(printf '%s\n' "$reply" | awk -F';' '$1 ~ /^[0-9]+$/ {n=$1} END {print n}')
  [[ -n "$id" ]] || { echo "Unrecognized sbatch response $reply" >&2; return 1; }
  printf '%s %s\n' "$phase" "$id" >&2
  printf '%s %s\n' "$phase" "$id" >> "$run/latest_jobs.txt"
  printf '%s' "$id"
}
: > "$run/latest_jobs.txt"
prep=$(submit_phase prepare --mem=8G)
deps=(--dependency="afterok:$prep" --kill-on-invalid-dep=yes)
stats=$(submit_phase stats --mem=12G "${deps[@]}" --array="1-$nt%$((nt<2?nt:2))")
if [[ -z "${GWAS_LD_BFILE:-}" ]]; then
  ld=$(submit_phase ld --mem=12G "${deps[@]}" --array="1-$nc%$((nc<3?nc:3))")
  stats="$stats:$ld"
fi
fit=$(submit_phase fit --mem=40G --dependency="afterok:$stats" --kill-on-invalid-dep=yes --array="1-$slots%$parallel")
collect=$(submit_phase collect --mem=12G --dependency="afterok:$fit" --kill-on-invalid-dep=yes)
printf 'GWAS collection job %s in %s\n' "$collect" "$run"
if [[ "$mode" != gwas ]]; then
  FU_AFTER_JOB="$collect" FU_GWAS_DIR="$run" bash job/slider_followup.sh submit "$mode"
fi
