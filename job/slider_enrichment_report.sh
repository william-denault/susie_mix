#!/usr/bin/env bash
# Run from the project root with submit, status or run. "both" selects the combined follow-up.
set -eo pipefail
umask 077
action=${1:-status}
mode=${2:-enrichment}
case "$mode" in enrichment|both) ;; *) echo "Choose enrichment or both." >&2; exit 2 ;; esac
case "$action" in
  worker) cd "${3:?missing project}" ;;
  submit|run|status) cd "$(dirname -- "${BASH_SOURCE[0]}")/.." ;;
  *) echo "Usage: bash job/slider_enrichment_report.sh submit|status|run [enrichment|both]" >&2; exit 2 ;;
esac

project=$PWD
code=script/analysis_slider_npmle_unimod/enrichment_report
summaries="$project/slider_fit_npmle_unimod/summaries"
input="${FU_OUT:-$summaries/followup}/$mode"
out="$summaries/enrichment_report"
if [[ "$mode" == both ]]; then out="$out/both"; fi
logs="$out/logs"
archive="$out/slider_enrichment_report.zip"
name="sldreport_$mode"

if [[ "$action" == status ]]; then
  if [[ -s "$out/latest_job" ]]; then
    id=$(<"$out/latest_job")
    log="$logs/report_$id.log"
    printf 'Latest report job %s\nLog %s\n' "$id" "$log"
    if [[ "$id" =~ ^[0-9]+$ ]] && command -v sacct >/dev/null; then
      sacct -X -j "$id" --format=JobID,JobName%28,State%22,ExitCode,Elapsed || true
    fi
    if [[ -s "$log" ]]; then tail -12 "$log"; fi
  else
    echo "No report job recorded for $mode."
  fi
  if [[ -s "$archive" ]]; then
    python3 - "$archive" <<'PY'
import sys, zipfile
with zipfile.ZipFile(sys.argv[1]) as z:
    print("Last successful report " + z.comment.decode("utf-8"))
PY
    printf 'Transfer %s\n' "$archive"
  else
    printf 'No completed ZIP yet. Expected path %s\n' "$archive"
  fi
  exit 0
fi

sha256sum --quiet -c "$code/SHA256SUMS.txt"
pointer="$input/latest_verified.txt"
[[ -s "$pointer" ]] || { echo "Missing verified results pointer $pointer" >&2; exit 1; }
mapfile -t lines < "$pointer"
[[ ${#lines[@]} == 1 ]] || { echo "Expected a single verified path in $pointer" >&2; exit 1; }
# Pointers are relative to the project, not the directory holding the pointer.
verified=$(cd -- "${lines[0]%$'\r'}" && pwd -P)
parent=$(cd -- "$input" && pwd -P)
key=${verified##*/}
if [[ ! "$key" =~ ^[a-f0-9]{32}$ || "$verified" != "$parent/$key" || ! -s "$verified/run_summary.csv" ]]; then
  echo "Invalid verified run directory $verified" >&2
  exit 1
fi
mkdir -p "$logs"
exec 9>"$out/.report.lock"
# An immediately scheduled worker may start before the submitting shell exits.
flock -w 20 9 || { echo "Report already being generated for $mode" >&2; exit 1; }
if [[ "$action" == submit ]]; then
  active=$(squeue -h -u "$USER" -n "$name" -o '%i %j %T')
  if [[ -n "$active" ]]; then printf 'Report already queued\n%s\n' "$active" >&2; exit 1; fi
  reply=$(sbatch --parsable --account="${SLURM_ACCOUNT:-pi-dfreedman}" --partition=caslake --qos=caslake \
    --cpus-per-task=1 --time=01:00:00 --mem=8G --job-name="$name" --chdir="$project" \
    --export=ALL --output="$logs/report_%j.log" "$project/job/slider_enrichment_report.sh" \
    worker "$mode" "$project" "$key")
  id=$(awk -F';' '$1~/^[0-9]+$/ {n=$1} END {print n}' <<< "$reply")
  [[ -n "$id" ]] || { echo "Unexpected sbatch response $reply" >&2; exit 1; }
  printf '%s\n' "$id" > "$out/latest_job"
  printf 'Submitted report job %s. Check with bash job/slider_enrichment_report.sh status %s\n' "$id" "$mode"
  exit 0
fi

if [[ "$action" == worker ]]; then
  [[ "$key" == "${4:?missing submitted key}" ]] ||
    { echo "Verified run changed since submission. Submit again to use the latest run." >&2; exit 1; }
  id=${SLURM_JOB_ID:?missing job ID}
else
  id="local_$(date '+%Y%m%d_%H%M%S')_$$"
  printf '%s\n' "$id" > "$out/latest_job"
  exec > >(tee "$logs/report_$id.log") 2>&1
fi
printf 'Using verified run %s\n' "$verified"
if type module >/dev/null 2>&1; then module load R/4.2.0; fi
unset R_LIBS
export R_LIBS_USER="/nonexistent/slider_report_library"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 BLIS_NUM_THREADS=1
export TMPDIR="${SLURM_TMPDIR:-${TMPDIR:-/tmp}}"
stage=$(mktemp -d "$out/.render.XXXXXXXX")
trap 'if [[ "$stage" == "$out"/.render.???????? ]]; then rm -rf -- "$stage"; fi' EXIT
reportdir="$stage/slider_enrichment_report"
Rscript --vanilla "$code/report.R" "$verified" "$reportdir"
python3 - "$reportdir" "$archive" "$id" "$key" <<'PY'
import os
from pathlib import Path
import sys
import zipfile

directory = Path(sys.argv[1])
for filename in ("index.html", "enrichment_report.pdf"):
    path = directory / filename
    if not path.is_file() or not path.stat().st_size:
        raise SystemExit("Missing or empty report file " + filename)
staged = str(directory.parent / "report.zip")
with zipfile.ZipFile(staged, "w", compression=zipfile.ZIP_DEFLATED) as z:
    z.comment = ("job " + sys.argv[3] + ", verified run " + sys.argv[4]).encode("utf-8")
    for path in sorted(directory.rglob("*")):
        if path.is_symlink():
            raise SystemExit("Cannot bundle a symbolic link " + str(path))
        if path.is_file():
            z.write(str(path), path.relative_to(directory.parent).as_posix())
with zipfile.ZipFile(staged) as z:
    bad = z.testzip()
    if bad:
        raise SystemExit("ZIP verification failed for " + bad)
os.replace(staged, sys.argv[2])
PY
printf 'Completed report job %s\nTransfer %s\n' "$id" "$archive"
