#!/usr/bin/env bash
# Shell dispatch mocks only. Run from the project root; no RCC jobs or R fits.
set -euo pipefail
bash() { "$BASH" "$@"; }; export -f bash
repo=$(pwd)
work=$(mktemp -d "$repo/tmp/scan_shell_v2.XXXXXXXX")
mkdir -p "$work/bin" "$work/project" "$work/scratch"
cat > "$work/bin/Rscript" <<'EOF'
#!/usr/bin/env sh
printf '%s\n' "R_ARGV=$*" "MEM=${SCAN_JOB_MEMORY_MIB:-}" "PLINK=${SCAN_PLINK_MEMORY_MIB:-}" "RLIB=$R_LIBS_USER" "THREADS=$OMP_NUM_THREADS/$OPENBLAS_NUM_THREADS" >> "$TEST_LOG"
EOF
cat > "$work/bin/python3" <<'EOF'
#!/usr/bin/env sh
printf '%s\n' "PY_ARGV=$*" >> "$TEST_LOG"
EOF
if command -v chmod >/dev/null 2>&1; then chmod +x "$work/bin/Rscript" "$work/bin/python3"; fi
flock() { :; }; export -f flock
module() { :; }; export -f module
export PATH="$work/bin:$PATH" TEST_LOG="$work/arguments.txt" SLURM_TMPDIR="$work/scratch"
bash -n "$repo/slider_fit_npmle_unimod/runtime/job.sh"
bash -n "$repo/slider_fit_npmle_unimod/run.sh"
bash "$repo/slider_fit_npmle_unimod/runtime/job.sh" "$work/project" recovery aaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaa
[[ ! -e "$work/project/slider_fit_npmle_unimod/current" ]]
SUSIE_MIX_PROJECT_DIR="$work/project" bash "$repo/slider_fit_npmle_unimod/run.sh" status
[[ ! -e "$work/project/slider_fit_npmle_unimod/current" ]]
SUSIE_MIX_PROJECT_DIR="$work/project" bash "$repo/slider_fit_npmle_unimod/run.sh" start
bash "$repo/slider_fit_npmle_unimod/runtime/job.sh" "$work/project" prepare
SLURM_MEM_PER_NODE=24576 bash "$repo/slider_fit_npmle_unimod/runtime/job.sh" "$work/project" gene npmle 18263
SLURM_MEM_PER_NODE=49152 bash "$repo/slider_fit_npmle_unimod/runtime/job.sh" "$work/project" gene unimodal 1
bash "$repo/slider_fit_npmle_unimod/runtime/job.sh" "$work/project" analysis 5
bash "$repo/slider_fit_npmle_unimod/runtime/job.sh" "$work/project" check
bash "$repo/slider_fit_npmle_unimod/runtime/job.sh" "$work/project" controller resume
SUSIE_MIX_PROJECT_DIR="$work/project" bash "$repo/slider_fit_npmle_unimod/run.sh" resume
if SLURM_MEM_PER_NODE=24576 bash "$repo/slider_fit_npmle_unimod/runtime/job.sh" "$work/project" gene invalid 1; then exit 1; fi
if SLURM_MEM_PER_NODE=24576 bash "$repo/slider_fit_npmle_unimod/runtime/job.sh" "$work/project" gene npmle x; then exit 1; fi
grep -q 'gene npmle 18263' "$TEST_LOG"
grep -q 'gene unimodal 1' "$TEST_LOG"
grep -q 'PLINK=18432' "$TEST_LOG"
grep -q 'PLINK=36864' "$TEST_LOG"
grep -q 'run_analysis.R.* 5' "$TEST_LOG"
grep -q 'scheduler.py control.*--resume-action resume' "$TEST_LOG"
grep -q 'submit.py status' "$TEST_LOG"
grep -q 'recovery.py control.*--token aaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaa' "$TEST_LOG"
grep -q 'submit.py start' "$TEST_LOG"
grep -q 'submit.py resume' "$TEST_LOG"
grep -q 'RLIB=/nonexistent/slider_fixed_prior_library' "$TEST_LOG"
grep -q 'THREADS=1/1' "$TEST_LOG"
printf 'PASS: individual gene/method routing, final gene index, controller dispatch, explicit analysis IDs, resources and syntax.\nFixture: %s\n' "$work"
