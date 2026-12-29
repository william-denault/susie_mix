#!/usr/bin/env bash
# Run from the RCC susie_mix root. The previous deployment is read only.
set -eo pipefail
umask 077
here=mix18_recover
base=enrichment/comparison/mix18_segdup
pointer=$base/recovery_key.txt
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1

fail() { echo "$*" >&2; exit 1; }
check_sources() {
    sha256sum --quiet -c "$here/SHA256SUMS"
    sha256sum --quiet -c enrich_segdup/SHA256SUMS
    sha256sum --quiet -c mix18_followup/SHA256SUMS
}
load_r() {
    module load R/4.2.0
    module load gsl
    if [[ -n ${SLURM_TMPDIR:-} ]]; then export TMPDIR="$SLURM_TMPDIR"; fi
}
use_key() {
    [[ $1 =~ ^[0-9a-f]{32}$ ]] || fail "Invalid recovery key."
    export MIX18_KEY="$1"
    out=$base/$MIX18_KEY
    jobs=$out/recovery_jobs.tsv
    follow=enrichment/comparison/mix18_followup/$MIX18_KEY
}
preflight() {
    local result key
    check_sources
    load_r
    unset MIX18_KEY
    result=$(Rscript --vanilla "$here/run.R" preflight) || {
        printf '%s\n' "$result" >&2
        fail "Recovery preflight failed."
    }
    printf '%s\n' "$result"
    key=$(printf '%s\n' "$result" | sed -n 's/^MIX18_KEY=//p')
    use_key "$key"
    bash mix18_followup/run.sh preflight
}
submit() {
    local stage=$1 name=$2 hours=$3 dependency=$4 response
    local opts=()
    if [[ $stage == worker ]]; then opts+=(--array=1-64%4); fi
    if [[ -n $dependency ]]; then
        opts+=(--dependency="afterok:$dependency" --kill-on-invalid-dep=yes)
    fi
    response=$(sbatch --parsable --account="${MIX_ACCOUNT:-pi-dfreedman}" --partition=caslake \
        --job-name="$name" --time="${hours}:00:00" --mem=64G --cpus-per-task=2 \
        --chdir="$(pwd -P)" --output="$base/logs/%x_%A_%a.log" --export=ALL \
        "${opts[@]}" "$here/run.sh" _task "$MIX18_KEY" "$stage")
    last=${response%%;*}
    [[ $last =~ ^[0-9]+$ ]] || fail "Check sbatch response before retrying: $response"
    printf '%s\t%s\n' "$stage" "$last" | tee -a "$jobs"
}
require_idle() {
    local active job name dir root
    root=$(pwd -P)
    active=$(squeue -h -u "${USER:?}" -o '%F|%j|%Z') || fail "Could not verify the queue."
    while IFS='|' read -r job name dir; do
        [[ -n $job ]] || continue
        if [[ $dir == "$root" && ( $name == mx18* || $name == mf_* ) ]]; then
            fail "Job $job ($name) is still active in this project. Use status."
        fi
        if [[ -s $jobs ]] && grep -Fqx "$job" <(cut -f2 "$jobs"); then
            fail "Recovery job $job is still active. Use status."
        fi
    done <<< "$active"
}
launch() {
    local mode=$1 id= prior= state
    preflight
    mkdir -p "$out" "$base/logs"
    lock=$out/.submission_lock
    mkdir "$lock" 2>/dev/null || fail "Submission lock present at $lock. Check status."
    trap 'rmdir "$lock"' EXIT
    require_idle
    if [[ -s $follow/latest.txt ]]; then
        id=$(cat "$follow/latest.txt")
        [[ $id =~ ^[0-9]{8}T[0-9]{6}_[0-9]+$ ]] || fail "Invalid follow-up run identifier."
        prior=$follow/$id
        [[ ! -s $prior/review.zip ]] || fail "Already completed at $prior/review.zip"
    fi
    if [[ $mode == start ]]; then
        [[ ! -s $jobs && ! -e $out/review.zip && -z $prior ]] ||
            fail "Recovery already started. Check status and use retry only after a failure."
    else
        [[ -f $pointer && $(cat "$pointer") == "$MIX18_KEY" ]] ||
            fail "No matching recovery to retry. Check the key and inputs."
    fi
    printf '%s\n' "$MIX18_KEY" > "$pointer.new.$$"
    mv "$pointer.new.$$" "$pointer"
    if [[ -e $out/review.zip ]]; then
        # A ZIP may be visible while the report is writing or after a failed write.
        report=$(awk '$1=="report"{id=$2} END{print id}' "$jobs")
        [[ $report =~ ^[0-9]+$ ]] || fail "No previous report job ID. Inspect $out."
        state=$(sacct -X -n -P -j "$report" -o State | cut -d'|' -f1)
        [[ $state == COMPLETED && -s $out/review.zip ]] ||
            fail "Check the previous report $report and its ZIP before retrying."
        if [[ -n $prior && -s $prior/cache/plan.rds ]]; then
            bash mix18_followup/run.sh resume "$id"
        else
            bash mix18_followup/run.sh start
        fi
        return
    fi
    submit audit mx18audit 04 ""
    submit worker mx18 23 "$last"
    submit report mx18report 08 "$last"
    report=$last
    echo "Enrichment report job $report. Follow-up requires its success."
    bash mix18_followup/run.sh start "$report"
}
case "${1:-}" in
    preflight) preflight ;;
    start|retry) launch "$1" ;;
    status)
        [[ -s $pointer ]] || fail "No recovery key recorded. Start recovery first."
        use_key "$(cat "$pointer")"
        python3 "$here/check_progress.py" --key "$MIX18_KEY" --logs
        ;;
    _task)
        use_key "${2:?Missing key}"
        check_sources
        load_r
        case "$3" in
            audit) exec Rscript --vanilla "$here/run.R" audit ;;
            worker) exec Rscript --vanilla "$here/run.R" run "${SLURM_ARRAY_TASK_ID:?}" 64 ;;
            report) exec Rscript --vanilla "$here/run.R" combine ;;
            *) fail "Unknown recovery task" ;;
        esac
        ;;
    *) fail "Usage: bash $here/run.sh preflight | start | status | retry" ;;
esac
