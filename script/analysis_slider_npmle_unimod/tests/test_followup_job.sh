#!/usr/bin/env bash
# Run from project root. No real sbatch calls or project input changes.
set -euo pipefail
mkdir -p tmp
work=$(mktemp -d tmp/followup-job.XXXXXXXX)
rel=script/analysis_slider_npmle_unimod
mkdir -p "$work/job" "$work/$rel" "$work/slider_fit_npmle_unimod/current" "$work/data/slider_enrichment_coloc"
cp job/slider_followup.sh "$work/job/"
cd "$work"
export USER=test FU_WORKERS=7 FU_PARALLEL=3
unset FU_INPUT FU_OUT FU_GWAS_DIR FU_AFTER_JOB
sha256sum job/slider_followup.sh > "$rel/FOLLOWUP_SHA256SUMS.txt"
for file in slider_fit_npmle_unimod/current/{manifest,SCAN_COMPLETE}.rds \
            data/slider_enrichment_coloc/annotations.csv; do
  printf 'test\n' > "$file"
done
flock() { return 0; }
squeue() { if [[ -e active ]]; then echo '12 sldfu_both_extract RUNNING'; fi; }
sbatch() {
  printf '%s\n' "$*" >> submissions
  printf '%s;cluster\n' "$(wc -l < submissions)"
}
module() { :; }
Rscript() { printf '%s\n' "$*" > r_args; }
export -f sbatch squeue flock module Rscript
if bash job/slider_followup.sh submit both; then exit 1; fi
[[ ! -e submissions ]]
echo test > data/slider_enrichment_coloc/gwas.csv
bash job/slider_followup.sh submit both
[[ $(wc -l < submissions) -eq 4 ]]
grep -q 'afterok:1 .*--array=1-7%3' submissions
grep -q 'afterok:2 .*--array=1-2 ' submissions
grep -q 'afterok:3 .* verify$' submissions
touch active
if bash job/slider_followup.sh submit both; then exit 1; fi
[[ $(wc -l < submissions) -eq 4 ]]
# A spooled worker must change to the supplied root, independent of its script path.
export SLURM_ARRAY_TASK_ID=4 SLURM_ARRAY_TASK_COUNT=7
# exec cannot call a Bash function, so provide an executable stub.
mkdir bin
printf '%s\n' '#!/usr/bin/env bash' 'printf "%s\\n" "$*" > r_args' > bin/Rscript
chmod +x bin/Rscript
export PATH="$PWD/bin:$PATH"
bash job/slider_followup.sh worker both "$PWD" extract
grep -q 'followup.R both extract 4 7' r_args
echo 'PASS mocked Slurm submission, job dependencies, guards and array worker'
