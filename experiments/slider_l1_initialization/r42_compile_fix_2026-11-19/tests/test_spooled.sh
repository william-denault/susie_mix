#!/usr/bin/env bash
set -euo pipefail
launcher=$1
work=$2
root="$work/native run"
repair="$root/environment/r42_compile_fix_2026-11-19"
mkdir -p "$repair" "$work/spool"
printf '# repair fixture\n' > "$repair/repair.py"
cp "$launcher" "$work/spool/slurm_script"
module() { :; }
exec() {
    [[ $# == 5 && $1 == python3 && $2 == "$repair/repair.py" && $3 == job && $4 == --key && $5 == compile_001 ]]
    [[ -f $2 ]]
}
source "$work/spool/slurm_script" "$root" "$repair" compile_001
echo 'PASS: compiler repair launcher works after copying to a Slurm spool path.'
