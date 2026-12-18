#!/usr/bin/env bash
# Midway3 recovery for the combined GWAS and follow-up run. Keep the frozen code intact.
set -eo pipefail
umask 077
action=${1:-status}
if [[ "$action" == worker ]]; then
  cd "${2:?missing project}"
else
  cd "$(dirname -- "${BASH_SOURCE[0]}")/.."
fi
rel=script/analysis_slider_npmle_unimod
export FU_INPUT="${FU_INPUT:-data/slider_enrichment_coloc}"
[[ "$FU_INPUT" == /* ]] || FU_INPUT="$PWD/$FU_INPUT"
export GWAS_RUN="${GWAS_RUN:-starter_v1}" FU_MPRA=1 PYTHONDONTWRITEBYTECODE=1
[[ "$GWAS_RUN" =~ ^[A-Za-z0-9_][A-Za-z0-9_.-]*$ ]] || exit 2
run="$FU_INPUT/runs/$GWAS_RUN"
work="$run/https"
if [[ "$action" == status ]]; then
  [[ -s "$work/latest_job" ]] || { echo "No HTTPS job recorded in $work"; exit 0; }
  id=$(<"$work/latest_job")
  log="$work/check_$id.log"
  printf 'HTTPS job %s in %s\n' "$id" "$log"
  if [[ -s "$log" ]]; then
    if [[ -s "$work/jobs_$id.txt" ]]; then
      grep -E '^(PASS |Validated |K562 measured|HepG2 measured|Verification job)' "$log" || true
    else
      tail -35 "$log"
    fi
  fi
  ids=$id
  if [[ -s "$work/jobs_$id.txt" ]]; then
    ids="$id,$(awk '{print $2}' "$work/jobs_$id.txt" | paste -sd, -)"
  fi
  sacct -X -j "$ids" --format=JobID%22,JobName%24,State%22,ExitCode,Elapsed
  exit 0
fi
case "$action" in
  worker|submit|check|download) ;;
  *) echo "Usage: bash job/slider_gwas_https.sh submit|status|check|download" >&2; exit 2 ;;
esac
sha256sum --quiet -c "$rel/FOLLOWUP_SHA256SUMS.txt"
sha256sum --quiet -c "$rel/gwas_https/SHA256SUMS.txt"
if [[ "$action" == submit ]]; then
  mkdir -p "$work"
  exec 9>"$FU_INPUT/.submit.lock"
  flock -n 9 || { echo "A GWAS submission is already in progress." >&2; exit 1; }
  active=$(squeue -h -u "$USER" -o '%i %j %T %M %R' | awk '$2~/^sld(gw|fu|env)_/')
  if [[ -n "$active" ]]; then
    printf 'Slider jobs already active\n%s\n' "$active" >&2
    exit 1
  fi
  reply=$(sbatch --parsable --job-name=sldenv_https --partition=caslake --qos=caslake \
    --account="${SLURM_ACCOUNT:-pi-dfreedman}" --time=00:20:00 --mem=4G --cpus-per-task=1 \
    --chdir="$PWD" --export=ALL --output="$work/check_%j.log" \
    "$PWD/job/slider_gwas_https.sh" worker "$PWD")
  id=$(awk -F';' '$1~/^[0-9]+$/ {n=$1} END {print n}' <<< "$reply")
  [[ -n "$id" ]] || { echo "Unexpected sbatch output $reply" >&2; exit 1; }
  printf '%s\n' "$id" > "$work/latest_job"
  echo "HTTPS job $id. Check once with bash job/slider_gwas_https.sh status"
  exit 0
fi

if [[ -z "${GWAS_PYTHON:-}" ]]; then
  module load python/3.11.9
  GWAS_PYTHON=$(python3 -c 'import sys; print(sys.executable)')
fi
export GWAS_PYTHON
"$GWAS_PYTHON" -c 'import sys; sys.exit(0 if sys.version_info >= (3,9) else "Set GWAS_PYTHON to Python 3.9+")'
if [[ "$action" == worker ]]; then
  sha256sum --quiet -c "$rel/gwas_r/SHA256SUMS.txt"
  module load R/4.2.0
  module load gsl
  unset R_LIBS
  GWAS_R_LIBRARY=$(<"$FU_INPUT/environment/gwas_R42/library.path")
  export GWAS_R_LIBRARY
  R_LIBS_USER="$GWAS_R_LIBRARY" Rscript --vanilla "$rel/gwas_r/check.R" "$run/plan.rds"
fi
"$GWAS_PYTHON" "$rel/prepare_mpra.py" --root "$FU_INPUT" --offline
ca=$("$GWAS_PYTHON" "$rel/gwas_https/check.py" "$FU_INPUT")
if [[ -n "$ca" ]]; then export SSL_CERT_FILE="$ca"; else unset SSL_CERT_FILE; fi
printf 'Validated HTTPS settings with %s\n' "${SSL_CERT_FILE:-Python defaults}"
case "$action" in
  check) echo "No jobs submitted." ;;
  download) bash job/slider_gwas.sh download ;;
  worker)
    bash job/slider_gwas.sh submit both
    cat "$run/latest_jobs.txt" "${FU_OUT:-slider_fit_npmle_unimod/summaries/followup}/both/latest_jobs.txt" \
      > "$work/jobs_$SLURM_JOB_ID.txt" ;;
esac
