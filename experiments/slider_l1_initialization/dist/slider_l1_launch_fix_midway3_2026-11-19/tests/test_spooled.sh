#!/usr/bin/env bash
set -euo pipefail
before=$1
after=$2
work=$3
root="$work/run with spaces"
expected="$root/repairs/l1_susie_resume_2026-11-19/runtime.py"
mkdir -p "$(dirname "$expected")" "$work/spool"
printf '# runtime fixture\n' > "$expected"
module() { :; }
# Capture exactly what the launcher would exec, without running R or Slurm.
exec() {
    printf '%s\n' "$@"
    [[ $1 == python3 && $2 == "$expected" && $3 == job && $4 == --root && $5 == "$root" && $6 == --key && $7 == full_environment_resume_002 ]]
    [[ -f $2 ]]
}
cp "$before" "$work/spool/slurm_script"
set +e
(source "$work/spool/slurm_script" "$root" full_environment_resume_002) > "$work/before.log" 2>&1
old_rc=$?
set -e
if [[ $old_rc == 0 ]]; then echo 'Original spooled launcher unexpectedly passed'; exit 1; fi
cp "$after" "$work/spool/slurm_script"
(source "$work/spool/slurm_script" "$root" full_environment_resume_002) > "$work/after.log" 2>&1
echo 'PASS: original copied launcher fails; fixed copied launcher resolves the installed runtime, including spaces in the run path.'
