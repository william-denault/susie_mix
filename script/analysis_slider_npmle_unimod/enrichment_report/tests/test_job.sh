#!/usr/bin/env bash
# From the project root. Test the real ZIP step with mocked Slurm and an Rscript stand-in.
set -euo pipefail
code=script/analysis_slider_npmle_unimod/enrichment_report
job=job/slider_enrichment_report.sh
mkdir -p tmp
tmp=$(mktemp -d tmp/enrichment-report.XXXXXXXX)
mkdir -p "$tmp/job" "$tmp/$code"
cp "$job" "$tmp/job/"
cd "$tmp"
export USER=test
unset SLURM_JOB_ID SLURM_ACCOUNT FU_OUT
base=slider_fit_npmle_unimod/summaries
source_dir="$base/followup/enrichment"
out="$base/enrichment_report"
archive="$out/slider_enrichment_report.zip"
key=0123456789abcdef0123456789abcdef
other=aaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaa
mkdir -p "$source_dir/$key" "$source_dir/$other" "$base/followup/both/$key"
for d in "$source_dir/$key" "$source_dir/$other" "$base/followup/both/$key"; do
  echo test > "$d/run_summary.csv"
done
echo fake > "$code/report.R"
sha256sum "$job" "$code/report.R" > "$code/SHA256SUMS.txt"
module() { [[ "$*" == "load R/4.2.0" ]]; }
flock() { :; }
squeue() { if [[ -e active ]]; then echo "100 sldreport_enrichment RUNNING"; fi; }
sacct() { echo "$*" >> accounting; echo "201 COMPLETED"; }
sbatch() {
  printf '%s\n' "$*" >> submissions
  printf 'Validation passed\n201;cluster\n'
}
Rscript() {
  [[ "$1" == --vanilla && "$2" == */report.R && "$3" == "$EXPECTED" && -s "$3/run_summary.csv" &&
      ! -e "$4" && "$4" == */slider_enrichment_report ]] || return 10
  mkdir -p "$4/tables"
  echo "<html>sample</html>" > "$4/index.html"
  echo estimate > "$4/tables/sample.csv"
  if [[ -f fail ]]; then return 20; fi
  if [[ ! -f incomplete ]]; then echo sample > "$4/enrichment_report.pdf"; fi
}
export -f module flock squeue sacct sbatch Rscript
bash -c '[[ $(type -t sbatch) == function && $(type -t squeue) == function && $(type -t Rscript) == function ]]'
if bash "$job" submit; then exit 1; fi
echo "$base/followup/both/$key" > "$source_dir/latest_verified.txt"
if bash "$job" submit; then exit 1; fi
printf '%s\n' "$source_dir/$key" > "$source_dir/latest_verified.txt"
touch active
if bash "$job" submit; then exit 1; fi
mv active idle
[[ ! -e submissions ]]
bash "$job" submit
grep -Fq -- '--account=pi-dfreedman --partition=caslake --qos=caslake' submissions
grep -Fq -- "worker enrichment $PWD $key" submissions
[[ $(<"$out/latest_job") == 201 ]]
export EXPECTED="$PWD/$source_dir/$key"
if SLURM_JOB_ID=201 bash "$job" worker enrichment "$PWD" "$other"; then exit 1; fi
SLURM_JOB_ID=201 bash "$job" worker enrichment "$PWD" "$key" > "$out/logs/report_201.log"
bash "$job" status > status.txt
grep -q ' -j 201 ' accounting
grep -Fq "Last successful report job 201, verified run $key" status.txt
grep -Fq "Transfer $PWD/$archive" status.txt
python3 - "$archive" <<'PY'
import sys, zipfile
with zipfile.ZipFile(sys.argv[1]) as f:
    assert set(f.namelist()) == set("slider_enrichment_report/" + p for p in
                                    ("index.html", "enrichment_report.pdf", "tables/sample.csv"))
    assert f.testzip() is None
PY
sha256sum "$archive" > saved.sha
touch fail
if bash "$job" run; then exit 1; fi
mv fail incomplete
if bash "$job" run; then exit 1; fi
mv incomplete done
sha256sum -c saved.sha
export EXPECTED="$PWD/$base/followup/both/$key"
echo "$EXPECTED" > "$base/followup/both/latest_verified.txt"
bash "$job" run both
[[ -s "$out/both/slider_enrichment_report.zip" ]]
sha256sum -c saved.sha
echo changed > "$code/report.R"
if bash "$job" submit; then exit 1; fi
[[ $(wc -l < submissions) -eq 1 ]]
echo "PASS verified run selection, submission, status, both modes, ZIP checks and rollback"
