#!/usr/bin/env bash
set -euo pipefail
bundle=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/.." && pwd)
work=$(mktemp -d "${TMPDIR:-/tmp}/inner100_spool.XXXXXX")
mkdir -p "$work/bin" "$work/run/inner100_2026-11-23/code" "$work/slurm"
cp -- "$bundle/job.sh" "$work/slurm/slurm_script"
cat > "$work/bin/python3" <<'STUB'
#!/usr/bin/env bash
printf '%s\n' "$@" > "$SMOKE_CAPTURE"
printf '%s\n' "${R_LIBS-UNSET}" "$R_LIBS_USER" "$OMP_NUM_THREADS" >> "$SMOKE_CAPTURE"
STUB
chmod +x "$work/bin/python3"
module() { :; }
export -f module
export PATH="$work/bin:$PATH" SMOKE_CAPTURE="$work/capture" R_LIBS=wrong R_LIBS_USER=wrong
bash "$work/slurm/slurm_script" "$work/run" w_000001
cat > "$work/expected" <<EOF
$work/run/inner100_2026-11-23/code/patch_runtime.py
job
--root
$work/run
--key
w_000001
UNSET
/nonexistent/slider_smooth_private_library
1
EOF
diff -u "$work/expected" "$work/capture"
for script in "$bundle"/*.sh; do bash -n "$script"; done
echo 'PASS: spooled launcher selects installed inner100 runtime; private library and single-thread environment retained.'
