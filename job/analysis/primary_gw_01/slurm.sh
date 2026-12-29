#!/bin/bash
# The login-node dispatcher supplies the resource requests and unique log paths.
set -euo pipefail
umask 077
cd "${SLURM_SUBMIT_DIR:?Submit from the Midway project root}"
pkg=primary_gw_01
stage=${1:?Missing stage}
out=${2:?Missing output path}
attempt=${3:?Missing attempt}
fingerprint=${4:?Missing fingerprint}
run="$out/attempts/$attempt"
# A stale or requeued job must not enter a newer attempt. Share the lock with
# concurrent workers, exclude submit/resume while any of these jobs is running.
exec 9>>"$out/submit.lock"
flock -s 9
[[ $(<"$out/current_attempt") == "$attempt" ]] || { echo 'Obsolete attempt.' >&2; exit 1; }
printf '%s  %s\n' "$fingerprint" "$run/inputs.sha256" | sha256sum --quiet -c -
sha256sum --quiet -c "$run/inputs.sha256"
sha256sum --quiet -c "$out/inputs.sha256"
sha256sum --quiet -c "$pkg/SHA256SUMS"
echo "Run $out, attempt $attempt, stage $stage, job ${SLURM_JOB_ID:?}"
if [[ "$stage" != setup && ! -s "$run/setup.ok" ]]; then
    echo 'Setup did not finish. See setup log.' >&2
    exit 1
fi
if [[ "$stage" == collect ]]; then
    # afterany runs even on a timeout. Never publish a subset as the full result.
    missing=0
    while IFS=$'\t' read -r task rest || [[ -n "$task" ]]; do
        if [[ ! -s "$out/done/$task.ok" ]]; then
            ((missing+=1))
            if ((missing <= 20)); then echo "Missing task $task" >&2; fi
        fi
    done < "$out/tasks.tsv"
    if ((missing)); then
        echo "$missing tasks incomplete. Inspect logs then run bash $pkg/submit.sh resume ${out##*/primary_gw_01_}" >&2
        exit 1
    fi
    python3 -B "$pkg/collect.py" "$out"
    test -s "$out/review.zip"
    echo "Ready to sync $out/review.zip"
    exit 0
fi
module load R/4.2.0
module load gsl
unset R_LIBS
export R_LIBS_USER="$HOME/R/frozen_slider_001_R42"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 BLIS_NUM_THREADS=1
export OMP_THREAD_LIMIT=1 RCPP_PARALLEL_NUM_THREADS=1 SUSIE_MIX_PROJECT_DIR="$PWD"
export SCAN_JOB_MEMORY_MIB=24576 SCAN_PLINK_MEMORY_MIB=18432
if [[ ! ${SLURM_MEM_PER_NODE:-} =~ ^[0-9]+$ ]] || ((SLURM_MEM_PER_NODE < SCAN_JOB_MEMORY_MIB)); then
    echo "Expected at least 24576 MiB per node. Received ${SLURM_MEM_PER_NODE:-unset}." >&2
    exit 1
fi
export TMPDIR="${SLURM_TMPDIR:-${TMPDIR:-/tmp}}"
case "$stage" in
    setup)
        # Only setup may install the private offline susieR fallback. Serialize
        # installs even when separate tagged runs start on different nodes.
        exec 8>>"$pkg/setup.lock"
        flock -x 8
        Rscript --vanilla "$pkg/run.R" setup "$out"
        printf '%s\n' "$SLURM_JOB_ID" > "$run/setup.ok"
        ;;
    worker)
        slot=${SLURM_ARRAY_TASK_ID:?Missing array task ID}
        [[ "$slot" =~ ^[1-9][0-9]*$ ]]
        task=$(sed -n "${slot}p" "$run/pending.txt")
        [[ "$task" =~ ^[1-9][0-9]*$ ]] || { echo "Invalid task for slot $slot" >&2; exit 1; }
        echo "Array slot $slot -> task $task"
        exec 8>>"$run/task_$task.lock"
        flock -n 8 || { echo "Task $task already running." >&2; exit 1; }
        if [[ ! -s "$out/done/$task.ok" ]]; then
            Rscript --vanilla "$pkg/run.R" worker "$out" "$task"
        fi
        test -s "$out/done/$task.ok" || { echo "Missing receipt for task $task" >&2; exit 1; }
        echo "Finished task $task"
        ;;
    *) echo "Unknown stage $stage" >&2; exit 2 ;;
esac
