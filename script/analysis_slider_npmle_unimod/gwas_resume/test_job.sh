#!/usr/bin/env bash
# Run from the project root. Exercise the real launchers in an isolated mock project.
set -euo pipefail
rel=script/analysis_slider_npmle_unimod
job=job/slider_gwas_resume.sh
mkdir -p tmp
work=$(mktemp -d tmp/gwas-resume.XXXXXXXX)
mkdir -p "$work/job" "$work/$rel/gwas_resume"
cp "$job" job/slider_gwas.sh job/slider_followup.sh "$work/job/"
cd "$work"

export USER=test
unset FU_INPUT FU_OUT FU_AFTER_JOB FU_GWAS_DIR FU_MPRA FU_METHODS FU_WORKERS FU_PARALLEL \
  GWAS_RUN GWAS_PYTHON GWAS_LD_BFILE GWAS_R_LIBRARY GWAS_TRAITS GWAS_CHROMS GWAS_SHARDS \
  GWAS_SLOTS GWAS_PARALLEL GWAS_LD_KEEP SLURM_JOB_ID SLURM_ARRAY_TASK_ID SLURM_ARRAY_TASK_COUNT
root=data/slider_enrichment_coloc
scan=slider_fit_npmle_unimod/current
mkdir -p "$scan" "$root/environment/gwas_R42" "$root/derived/gwas/crohn" \
  "$root/derived/ld" "$root/runs/starter_v1" mock/library
echo "$PWD/mock/library" > "$root/environment/gwas_R42/library.path"
export SSL_CERT_FILE="$PWD/mock/ca.pem"
echo simulated > "$SSL_CERT_FILE"
echo original > "$root/runs/starter_v1/plan.rds"
for f in "$scan"/{manifest,SCAN_COMPLETE}.rds "$root"/{annotations,mpra_annotations}.csv \
  "$root/derived/gwas/crohn/READY" "$root"/derived/ld/chr{1..22}.READY; do
  echo simulated > "$f"
done
sha256sum job/slider_gwas.sh job/slider_followup.sh > "$rel/FOLLOWUP_SHA256SUMS.txt"
sha256sum "$job" > "$rel/gwas_resume/SHA256SUMS.txt"

module() { :; }
flock() { :; }
squeue() { cat active; }
sacct() { printf '%s\n' "$*" >> accounting; }
Rscript() { printf '%s\n' "$*" >> r_calls; }
sbatch() {
  [[ "$SSL_CERT_FILE" == "$PWD/mock/ca.pem" && "$GWAS_R_LIBRARY" == "$PWD/mock/library" &&
     "$GWAS_PYTHON" == "$PWD/mock/python3" && "$*" == *--export=ALL* ]] || return 1
  printf '%s\n' "$*" >> submissions
  printf '%s %s %s\n' "$GWAS_RUN" "${FU_GWAS_DIR:-none}" "${FU_MPRA:-none}" >> submitted_env
  printf '%s;mock\n' "$((100 + $(wc -l < submissions)))"
}
export -f module flock squeue sacct Rscript sbatch
cat > mock/python3 <<'EOF'
#!/usr/bin/env bash
case "$1" in
  -c) if [[ "$2" == *sys.executable* ]]; then echo "$PWD/mock/python3"; fi ;;
  --version) echo 'Python 3.11.9' ;;
  */prepare_gwas_stats.py) printf 'ad\ncrohn\nplatelet_count\n' ;;
  *) printf '%s\n' "$*" >> python_calls ;;
esac
EOF
chmod +x mock/python3
export PATH="$PWD/mock:$PATH"
# Fail closed if a local shell cannot pass mock functions to the child job.
bash -c '[[ $(type -t sbatch) == function && $(type -t squeue) == function ]]'

echo '45 sldgw_stats RUNNING' > active
if bash "$job" submit both; then echo 'Duplicate GWAS submission accepted' >&2; exit 1; fi
[[ ! -e submissions ]]
echo '46 sldfu_enrichment_extract RUNNING' > active
bash "$job" submit both
[[ $(wc -l < submissions) -eq 8 && $(<"$root/runs/starter_v1/plan.rds") == original ]]
[[ -s "$root/runs/starter_v2/latest_jobs.txt" ]]
grep -Fxq 'prepare 101' "$root/runs/starter_v2/latest_jobs.txt"
grep -Fxq 'collect 104' "$root/runs/starter_v2/latest_jobs.txt"
grep -Fxq "starter_v2 $PWD/$root/runs/starter_v2 1" submitted_env
mapfile -t jobs < submissions
names=(sldgw_prepare sldgw_stats sldgw_fit sldgw_collect
       sldfu_both_prepare sldfu_both_extract sldfu_both_summarize sldfu_both_verify)
for i in "${!names[@]}"; do
  [[ " ${jobs[i]} " == *" --job-name=${names[i]} "* ]]
  if (( i )); then
    [[ " ${jobs[i]} " == *" --dependency=afterok:$((100 + i)) "* ]]
  else
    [[ "${jobs[i]}" != *--dependency* ]]
  fi
done
[[ " ${jobs[1]} " == *" --array=1,3%2 "* && " ${jobs[2]} " == *" --array=1-66%6 "* ]]
[[ " ${jobs[5]} " == *" --array=1-96%10 "* && " ${jobs[6]} " == *" --array=1-2 "* ]]
bash "$job" status
grep -q ' -j 101,102,103,104,105,106,107,108 ' accounting
export GWAS_PYTHON="$PWD/mock/python3"
for i in 1 3; do
  SLURM_ARRAY_TASK_ID=$i bash "$job" worker "$PWD" stats
done
if SLURM_ARRAY_TASK_ID=2 bash "$job" worker "$PWD" stats; then exit 1; fi
[[ $(wc -l < python_calls) -eq 2 ]]
grep -Fxq -- "-u $rel/gwas_resume/recover.py $PWD/$root ad" python_calls
grep -Fxq -- "-u $rel/gwas_resume/recover.py $PWD/$root platelet_count" python_calls
echo 'PASS duplicate guard, independent enrichment, missing traits only, cached LD, full fit and combined follow-up'
