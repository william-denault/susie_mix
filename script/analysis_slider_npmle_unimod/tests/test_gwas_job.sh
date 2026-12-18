#!/usr/bin/env bash
set -euo pipefail
mkdir -p tmp
work=$(mktemp -d tmp/gwas-job.XXXXXXXX)
rel=script/analysis_slider_npmle_unimod
mkdir -p "$work/job" "$work/$rel" "$work/data/slider_enrichment_coloc" "$work/slider_fit_npmle_unimod/current"
cp job/slider_gwas.sh job/slider_followup.sh "$work/job/"
cd "$work"
export USER=test GWAS_TRAITS=ad,crohn GWAS_CHROMS=1,5 GWAS_SHARDS=2 GWAS_PARALLEL=2 GWAS_SLOTS=3
unset FU_INPUT FU_OUT FU_AFTER_JOB FU_GWAS_DIR GWAS_RUN GWAS_PYTHON GWAS_LD_BFILE FU_MPRA
sha256sum job/*.sh > "$rel/FOLLOWUP_SHA256SUMS.txt"
for f in slider_fit_npmle_unimod/current/{manifest,SCAN_COMPLETE}.rds data/slider_enrichment_coloc/annotations.csv; do
  echo test > "$f"
done
flock() { return 0; }
squeue() { if [[ -e active ]]; then echo "55 sldgw_fit RUNNING"; fi; }
sbatch() {
  printf '%s\n' "$*" >> submissions
  if [[ "$*" == *sldfu_both_prepare* ]]; then
    [[ "$FU_MPRA" == 1 ]] || return 1
    echo "$FU_GWAS_DIR" > manifest_dir
  fi
  printf '%s;cluster\n' "$(wc -l < submissions)"
}
module() { :; }
Rscript() { printf '%s\n' "$*" >> r_args; }
python3() {
  if [[ "$*" == *--list ]]; then printf 'ad\ncrohn\n'; else printf '%s\n' "$*" >> py_args; fi
}
export -f sbatch squeue flock module Rscript python3
if GWAS_TRAITS=unknown bash job/slider_gwas.sh submit both; then exit 1; fi
[[ ! -e submissions ]]
bash job/slider_gwas.sh submit both
[[ $(wc -l < submissions) -eq 9 ]]
grep -q 'afterok:1 .*--array=1-2%2 .* stats$' submissions
grep -q 'afterok:1 .*--array=1-2%2 .* ld$' submissions
grep -q 'afterok:2:3 .*--array=1-3%2 .* fit$' submissions
grep -q 'afterok:4 .* collect$' submissions
grep -q 'afterok:5 .* worker both .* prepare$' submissions
grep -q 'afterok:8 .* verify$' submissions
grep -q 'data/slider_enrichment_coloc/runs/starter_v1$' manifest_dir
touch active
if bash job/slider_gwas.sh submit; then exit 1; fi
[[ $(wc -l < submissions) -eq 9 ]]
mv active inactive
for i in 1 2 3; do
  SLURM_ARRAY_TASK_ID=$i SLURM_ARRAY_TASK_COUNT=3 bash job/slider_gwas.sh worker "$PWD" fit
done
[[ $(sort -u r_args | wc -l) -eq 8 ]]
grep -q 'ad 1 1 2$' r_args
grep -q 'crohn 5 2 2$' r_args
echo "/bin/plink2" > "$(<manifest_dir)/plink.path"
SLURM_ARRAY_TASK_ID=2 bash job/slider_gwas.sh worker "$PWD" stats
SLURM_ARRAY_TASK_ID=2 bash job/slider_gwas.sh worker "$PWD" ld
grep -q 'trait crohn$' py_args
grep -q 'chrom 5 --plink /bin/plink2$' py_args
GWAS_LD_BFILE=custom bash job/slider_gwas.sh submit
[[ $(wc -l < submissions) -eq 13 ]]
grep -q 'afterok:11 .* fit$' submissions
bash job/slider_gwas.sh download
grep -q 'prepare_mpra.py --root' py_args
[[ $(grep -c 'download-only' py_args) -eq 4 ]]
echo 'PASS GWAS Slurm graph, external LD, full chromosome/trait/shard assignment and deferred coloc'
