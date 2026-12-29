#!/usr/bin/env bash
# Run from the existing susie_mix root. Input and output paths are isolated per run.
set -eo pipefail
umask 077
action=${1:-status}
case "$action" in
  worker) cd "${2:?missing project}" ;;
  submit|status|resume|check|download) cd "$(dirname -- "${BASH_SOURCE[0]}")/../.." ;;
  *) echo "Usage: bash job/enrichment/slider_expanded_enrichment.sh [check|download|submit|status|resume]" >&2; exit 2 ;;
esac
app=script/analysis/slider/expanded_enrichment
launch="$PWD/job/enrichment/slider_expanded_enrichment.sh"
export EXP_RUN=${EXP_RUN:-expanded_v1}
[[ $EXP_RUN =~ ^[a-zA-Z0-9][a-zA-Z0-9_-]{0,47}$ ]] || { echo "Invalid EXP_RUN" >&2; exit 2; }
data="$PWD/data/slider_enrichment_coloc"
export FU_OUT="$PWD/enrichment/comparison/${EXP_RUN}"
export FU_INPUT="$data/runs/exp_enrichment/$EXP_RUN"
out="$FU_OUT/enrichment"
logs="$FU_OUT/logs"
manifest="$app/SHA256SUMS.txt"
if [[ $action == status ]]; then
  printf 'Run %s\nLogs %s\n' "$EXP_RUN" "$logs"
  if [[ -s "$logs/jobs.txt" ]]; then
    cat "$logs/jobs.txt"
    ids=$(awk '{print $2}' "$logs/jobs.txt" | paste -sd, -)
    if command -v sacct >/dev/null; then sacct -X -j "$ids" --format=JobID%24,JobName%28,State%22,ExitCode,Elapsed || true; fi
  fi
  if [[ -s "$FU_OUT/COMPLETE" && -s "$FU_OUT/review.zip" ]]; then
    printf 'Verified review %s/review.zip\n' "$FU_OUT"
  else
    echo "No completed review. Inspect logs before resume."
  fi
  exit 0
fi
sha256sum --quiet -c "$manifest"
if [[ $action == check ]]; then echo "Package checksums passed"; exit 0; fi
load_python() {
  if [[ -z "${EXP_PYTHON:-}" ]] && type module >/dev/null 2>&1; then module load python/3.11.9; fi
  python=${EXP_PYTHON:-python3}
  "$python" -B -c 'import sys; assert sys.version_info >= (3,9), "Set EXP_PYTHON to Python 3.9+"'
  if [[ -s /etc/pki/tls/certs/ca-bundle.crt ]]; then export SSL_CERT_FILE=/etc/pki/tls/certs/ca-bundle.crt; fi
}
if [[ $action == download ]]; then
  load_python
  exec "$python" -B "$app/tracks.py" "$FU_INPUT" --download-only
fi
if [[ $action == resume || $action == worker ]]; then
  [[ -s "$logs/design.txt" ]] || { echo "Missing run design. Use submit for a new EXP_RUN." >&2; exit 2; }
  read -r EXP_METHODS EXP_ENCODE EXP_EQTL EXP_WORKERS EXP_BOOTSTRAP pinned < "$logs/design.txt"
  [[ ${pinned} == "$(sha256sum "$manifest" | cut -d' ' -f1)" ]] || { echo "Release changed. Choose a new EXP_RUN." >&2; exit 1; }
fi
export EXP_METHODS=${EXP_METHODS:-npmle} EXP_ENCODE=${EXP_ENCODE:-1} EXP_EQTL=${EXP_EQTL:-1}
export EXP_WORKERS=${EXP_WORKERS:-96} EXP_BOOTSTRAP=${EXP_BOOTSTRAP:-1000}
export FU_METHODS="$EXP_METHODS" FU_MPRA=0 FU_BOOTSTRAP="$EXP_BOOTSTRAP" FU_ANNOTATION_MASS=0.8
if [[ $action == worker ]]; then
  phase=${3:?phase}
  if [[ $phase == prepare || $phase == review ]]; then load_python; fi
  if type module >/dev/null 2>&1; then module load R/4.2.0; module load gsl; fi
  unset R_LIBS
  lib="$data/environment/gwas_R42/library.path"
  if [[ -z "${EXP_R_LIBRARY:-}" && -s "$lib" ]]; then export R_LIBS_USER="$(head -n 1 "$lib")"; fi
  if [[ -n "${EXP_R_LIBRARY:-}" ]]; then export R_LIBS_USER="$EXP_R_LIBRARY"; fi
  export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 BLIS_NUM_THREADS=1
  export TMPDIR="${SLURM_TMPDIR:-${TMPDIR:-/tmp}}"
  if [[ $phase == prepare ]]; then
    Rscript --vanilla -e 'stopifnot(requireNamespace("data.table", quietly=TRUE))'
    if [[ ! -f "$FU_INPUT/READY" ]]; then
      mkdir -p "$FU_INPUT"
      if [[ $EXP_EQTL == 1 ]]; then "$python" -B "$app/eqtl.py" "$FU_INPUT"; fi
      "$python" -B "$app/tracks.py" "$FU_INPUT" --encode "$EXP_ENCODE" --eqtl "$EXP_EQTL"
      sha256sum "$FU_INPUT/annotations.csv" > "$FU_INPUT/.ready"
      mv "$FU_INPUT/.ready" "$FU_INPUT/READY"
    fi
    sha256sum --quiet -c "$FU_INPUT/READY"
    if [[ -s "$out/plan.rds" ]]; then phase=validate; fi
  fi
  Rscript --vanilla "$app/analysis.R" "$phase" "${SLURM_ARRAY_TASK_ID:-1}" "$EXP_WORKERS"
  if [[ $phase == review ]]; then
    key=$(head -n 1 "$out/latest_verified.txt")
    Rscript --vanilla script/plot/enrichment/slider_expanded.R "$key/review/primary_npmle_vs_susie1.0"
    "$python" -B "$app/package_review.py" "$FU_OUT" "$FU_INPUT"
  fi
  exit 0
fi

[[ $EXP_METHODS =~ ^(npmle|both)$ && $EXP_ENCODE =~ ^[01]$ && $EXP_EQTL =~ ^[01]$ ]] || exit 2
limit=${EXP_PARALLEL:-10}
[[ $EXP_WORKERS =~ ^[1-9][0-9]*$ && $limit =~ ^[1-9][0-9]*$ && $EXP_BOOTSTRAP =~ ^[1-9][0-9]*$ ]] || exit 2
if (( limit > EXP_WORKERS )); then limit=$EXP_WORKERS; fi
for f in slider_fit_npmle_unimod/current/{manifest,SCAN_COMPLETE}.rds "$data/annotations.csv"; do
  [[ -s "$f" ]] || { echo "Missing fixed scan or starter annotations: $f" >&2; exit 1; }
done
[[ -d results && -d slider_fit_npmle_unimod/current/npmle/iteration_001/results ]] || { echo 'Missing deployed fit folders' >&2; exit 1; }
if [[ $EXP_METHODS == both ]]; then [[ -d slider_fit_npmle_unimod/current/unimodal/iteration_001/results ]] || exit 1; fi
if [[ $action == submit ]]; then
  mkdir -p "$(dirname "$FU_OUT")"
  [[ ! -e "$FU_INPUT" ]] && mkdir "$FU_OUT" || { echo "Choose a new EXP_RUN or use resume." >&2; exit 1; }
  mkdir "$logs"
  printf '%s %s %s %s %s %s\n' "$EXP_METHODS" "$EXP_ENCODE" "$EXP_EQTL" "$EXP_WORKERS" "$EXP_BOOTSTRAP" "$(sha256sum "$manifest" | cut -d' ' -f1)" > "$logs/design.txt"
  cp "$manifest" "$logs/release.sha256"
fi
exec 9>"$logs/submit.lock"
flock -n 9 || exit 1
if [[ -s "$FU_OUT/COMPLETE" ]]; then echo "Already completed. Choose a new EXP_RUN."; exit 0; fi
if [[ -s "$logs/jobs.txt" ]]; then
  ids=$(awk '{print $2}' "$logs/jobs.txt" | paste -sd, -)
  active=$(squeue -h -u "$USER" -o '%A' | awk -v ids=",$ids," 'index(ids,"," $1 ",")')
  [[ -z "$active" ]] || { echo "Jobs still active. Check status." >&2; exit 1; }
  mv "$logs/jobs.txt" "$logs/jobs_$(date +%Y%m%dT%H%M%S)_$$.txt"
fi
chain=()
submit() {
  local phase=$1 reply id
  shift
  reply=$(sbatch --parsable --account="${SLURM_ACCOUNT:-pi-dfreedman}" --partition=caslake --qos=caslake \
    --cpus-per-task=1 --time=23:00:00 --chdir="$PWD" --export=ALL --job-name="sldexp_$phase" \
    --output="$logs/${phase}_%A_%a.log" "${chain[@]}" "$@" "$launch" worker "$PWD" "$phase")
  id=$(awk -F';' '$1~/^[0-9]+$/ {n=$1} END {print n}' <<<"$reply")
  [[ -n $id ]] || { echo "Unrecognized sbatch result $reply" >&2; exit 1; }
  printf '%s %s\n' "$phase" "$id" | tee -a "$logs/jobs.txt"
  chain=(--dependency="afterok:$id" --kill-on-invalid-dep=yes)
}
submit prepare --mem=24G
submit extract --mem=24G --array="1-$EXP_WORKERS%$limit"
submit summarize --mem=48G --array=1-2
submit review --mem=40G
printf "Run EXP_RUN=%s bash job/enrichment/slider_expanded_enrichment.sh status\n" "$EXP_RUN"
