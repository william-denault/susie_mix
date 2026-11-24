#!/usr/bin/env bash
set -euo pipefail
launcher=$1
work=$2
root="$work/run with spaces"
mkdir -p "$root/code" "$work/spool"
printf '# runtime fixture\n' > "$root/code/runtime.py"
cp "$launcher" "$work/spool/slurm_script"
module() { :; }
exec() {
    [[ $# == 7 && $1 == python3 && $2 == "$root/code/runtime.py" && $3 == job && $4 == --root && $5 == "$root" && $6 == --key && $7 == smoke_prepare_launch_001 ]]
    [[ -f $2 ]]
}
source "$work/spool/slurm_script" "$root" smoke_prepare_launch_001
echo 'PASS: copied Slurm launcher finds the new run runtime, including a path with spaces.'
