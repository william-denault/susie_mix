#!/usr/bin/env bash
# Midway3 starter recovery. Never change the archived launchers or the previous run.
set -eo pipefail
umask 077
action=${1:-status}
if [[ "$action" == worker ]]; then
  cd "${2:?missing project}"
  phase=${3:?missing phase}
else
  cd "$(dirname -- "${BASH_SOURCE[0]}")/.."
fi
rel=script/analysis_slider_npmle_unimod
export FU_INPUT="${FU_INPUT:-data/slider_enrichment_coloc}"
[[ "$FU_INPUT" == /* ]] || FU_INPUT="$PWD/$FU_INPUT"
export FU_OUT="${FU_OUT:-slider_fit_npmle_unimod/summaries/followup}"
export GWAS_RUN=starter_v2 GWAS_TRAITS=ad,crohn,platelet_count GWAS_SHARDS=1
export GWAS_CHROMS=1,2,3,4,5,6,7,8,9,10,11,12,13,14,15,16,17,18,19,20,21,22
export PYTHONDONTWRITEBYTECODE=1 FU_METHODS=both
run="$FU_INPUT/runs/$GWAS_RUN"
logs="$run/logs"
work="$rel/gwas_resume"
if [[ "$action" == status ]]; then
  echo "Logs in $logs"
  [[ -s "$run/latest_jobs.txt" ]] || { echo "No recovery jobs recorded."; exit 0; }
  ids=$(awk '{print $2}' "$run/latest_jobs.txt" | paste -sd, -)
  if [[ -s "$run/followup_jobs.txt" ]]; then
    ids="$ids,$(awk '{print $2}' "$run/followup_jobs.txt" | paste -sd, -)"
  fi
  sacct -X -j "$ids" --format=JobID%22,JobName%24,State%22,ExitCode,Elapsed
  stats=$(awk '$1=="stats"{print $2}' "$run/latest_jobs.txt")
  if [[ -n "$stats" ]]; then
    for log in "$logs/stats_${stats}_"{1,3}.log; do
      if [[ -s "$log" ]]; then echo "$log"; tail -4 "$log"; fi
    done
  fi
  if [[ -s "$run/gwas_counts.csv" ]]; then cat "$run/gwas_counts.csv"; fi
  exit 0
fi
sha256sum --quiet -c "$rel/FOLLOWUP_SHA256SUMS.txt"
sha256sum --quiet -c "$work/SHA256SUMS.txt"
if [[ "$action" == worker ]]; then
  case "$phase" in
    prepare)
      bash job/slider_gwas.sh worker "$PWD" prepare
      "$GWAS_PYTHON" -u "$work/recover.py" "$FU_INPUT" check-cache ;;
    stats)
      case "$SLURM_ARRAY_TASK_ID" in
        1) trait=ad ;;
        3) trait=platelet_count ;;
        *) exit 2 ;;
      esac
      exec "$GWAS_PYTHON" -u "$work/recover.py" "$FU_INPUT" "$trait" ;;
    fit|collect) exec bash job/slider_gwas.sh worker "$PWD" "$phase" ;;
    *) exit 2 ;;
  esac
  exit 0
fi
mode=${2:-both}
if [[ "$action" != submit || ( "$mode" != both && "$mode" != coloc ) ]]; then
  echo "Usage: bash job/slider_gwas_resume.sh submit [both|coloc]  or  status" >&2
  exit 2
fi
if [[ -n "${GWAS_LD_BFILE:-}${GWAS_LD_KEEP:-}" ]]; then
  echo "This starter recovery uses the completed 22-chromosome reference." >&2
  exit 2
fi
export FU_MPRA=1
if [[ "$mode" == coloc ]]; then export FU_MPRA=0; fi
for path in slider_fit_npmle_unimod/current/{manifest,SCAN_COMPLETE}.rds \
    "$FU_INPUT/environment/gwas_R42/library.path" "$FU_INPUT/derived/gwas/crohn/READY" \
    "$FU_INPUT"/derived/ld/chr{1..22}.READY; do
  [[ -s "$path" ]] || { echo "Missing cached input $path" >&2; exit 1; }
done
if [[ "$mode" == both ]]; then
  [[ -s "$FU_INPUT/annotations.csv" && -s "$FU_INPUT/mpra_annotations.csv" ]] ||
    { echo "Missing annotations or MPRA manifest" >&2; exit 1; }
  if [[ -s "$FU_INPUT/TRACK_SHA256SUMS.txt" ]]; then sha256sum --quiet -c "$FU_INPUT/TRACK_SHA256SUMS.txt"; fi
fi
if [[ -z "${GWAS_PYTHON:-}" ]]; then
  module load python/3.11.9
  GWAS_PYTHON=$(python3 -c 'import sys; print(sys.executable)')
fi
export GWAS_PYTHON
"$GWAS_PYTHON" -c 'import sys,ssl; sys.exit(0 if sys.version_info >= (3,9) else "Need Python 3.9+")'
export SSL_CERT_FILE="${SSL_CERT_FILE:-/etc/pki/tls/certs/ca-bundle.crt}"
[[ -s "$SSL_CERT_FILE" ]] || { echo "Set SSL_CERT_FILE to the RCC CA bundle." >&2; exit 1; }
unset R_LIBS
GWAS_R_LIBRARY=$(<"$FU_INPUT/environment/gwas_R42/library.path")
export GWAS_R_LIBRARY
mkdir -p "$logs"
exec 8>"$FU_INPUT/.submit.lock"
flock -n 8 || { echo "Another GWAS submission is in progress." >&2; exit 1; }
active=$(squeue -h -u "$USER" -o '%i %j %T %M %R' |
  awk '$2~/^sld(gw|env)_/ || $2~/^sldfu_(both|coloc)_/')
if [[ -n "$active" ]]; then
  printf 'GWAS or coloc jobs already active\n%s\n' "$active" >&2
  exit 1
fi
queue=(--parsable --account="${SLURM_ACCOUNT:-pi-dfreedman}" --partition=caslake --qos=caslake
       --cpus-per-task=1 --time=23:00:00 --chdir="$PWD" --export=ALL)
submit_phase() {
  local phase=$1 reply id
  shift
  reply=$(sbatch "${queue[@]}" --job-name="sldgw_$phase" --output="$logs/${phase}_%A_%a.log" \
    "$@" "$PWD/job/slider_gwas_resume.sh" worker "$PWD" "$phase") || return 1
  id=$(awk -F';' '$1~/^[0-9]+$/ {n=$1} END {print n}' <<< "$reply")
  [[ -n "$id" ]] || { echo "Unexpected sbatch response $reply" >&2; return 1; }
  printf '%s %s\n' "$phase" "$id" >&2
  printf '%s %s\n' "$phase" "$id" >> "$run/latest_jobs.txt"
  printf '%s' "$id"
}
: > "$run/latest_jobs.txt"
: > "$run/followup_jobs.txt"
prep=$(submit_phase prepare --mem=8G)
stats=$(submit_phase stats --mem=12G --array=1,3%2 --dependency="afterok:$prep" --kill-on-invalid-dep=yes)
fit=$(submit_phase fit --mem=40G --array=1-66%6 --dependency="afterok:$stats" --kill-on-invalid-dep=yes)
collect=$(submit_phase collect --mem=12G --dependency="afterok:$fit" --kill-on-invalid-dep=yes)
FU_AFTER_JOB="$collect" FU_GWAS_DIR="$run" bash job/slider_followup.sh submit "$mode"
cp "$FU_OUT/$mode/latest_jobs.txt" "$run/followup_jobs.txt"
echo "Check with bash job/slider_gwas_resume.sh status"
