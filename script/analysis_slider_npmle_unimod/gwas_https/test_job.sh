#!/usr/bin/env bash
# Run from a fresh test directory containing the original and both recovery bundles.
# Stub the Slurm commands and verify the job handoff with the original launchers.
set -eo pipefail
[[ ! -e slider_fit_npmle_unimod/current && ! -e data/slider_enrichment_coloc/environment ]] || exit 2
export USER=test
unset GWAS_PYTHON GWAS_R_LIBRARY SSL_CERT_FILE FU_INPUT GWAS_RUN GWAS_LD_BFILE
root=data/slider_enrichment_coloc
mkdir -p slider_fit_npmle_unimod/current "$root/environment/gwas_R42" mock
echo "$PWD/dummy_library" > "$root/environment/gwas_R42/library.path"
for path in slider_fit_npmle_unimod/current/{manifest,SCAN_COMPLETE}.rds "$root/annotations.csv"; do
  echo simulated > "$path"
done
module() { return 0; }
squeue() { if [[ -f busy ]]; then echo '110 sldenv_https RUNNING'; fi; }
sacct() { echo "$*" > accounting; }
flock() { return 0; }
sbatch() {
  if [[ "$*" == *sldenv_https* ]]; then echo '110;test'; return; fi
  [[ "$GWAS_R_LIBRARY" == "$PWD/dummy_library" && "$SSL_CERT_FILE" == /trusted/bundle &&
     "$FU_MPRA" == 1 && "$*" == *--export=ALL* ]] || return 1
  echo "$*" >> submitted
  echo "$((110 + $(wc -l < submitted)));test"
}
Rscript() { [[ "$R_LIBS_USER" == "$PWD/dummy_library" && "$2" == */gwas_r/check.R ]]; }
export -f module squeue sacct flock sbatch Rscript
cat > mock/python3 <<'EOF'
#!/usr/bin/env bash
case "$1" in
  -c) if [[ "$2" == *sys.executable* ]]; then echo "$PWD/mock/python3"; fi ;;
  */prepare_mpra.py) [[ "$*" == *--offline* ]] || exit 1 ;;
  */gwas_https/check.py) [[ ! -f fail ]] || exit 1; echo /trusted/bundle ;;
  */prepare_gwas_stats.py) printf 'ad\ncrohn\nplatelet_count\n' ;;
  --version) echo 'Python 3.11.9' ;;
  *) exit 1 ;;
esac
EOF
chmod +x mock/python3
export PATH="$PWD/mock:$PATH"
job=job/slider_gwas_https.sh
bash "$job" submit
touch busy fail
if bash "$job" submit; then exit 1; fi
if SLURM_JOB_ID=110 bash "$job" worker "$PWD"; then exit 1; fi
[[ ! -e submitted ]]
bash "$job" status
grep -q ' -j 110 ' accounting
mv fail fixed
SLURM_JOB_ID=110 bash "$job" worker "$PWD"
[[ $(wc -l < submitted) -eq 9 ]]
grep -q 'sldfu_both_prepare .*--dependency=afterok:115 ' submitted
grep -q 'sldfu_both_verify .*--dependency=afterok:118 ' submitted
bash "$job" status
grep -q ' -j 110,111,112,113,114,115,116,117,118,119 ' accounting
echo "PASS failure stop, duplicate check, exported CA, R library, MPRA, both jobs and Slurm status"
