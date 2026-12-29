#!/usr/bin/env bash
# From the susie_mix project root, bash tissue_dnase/run.sh submit [fitted|global]
# Run status or resume with an optional run ID. Both default to the latest run.
set -eo pipefail
umask 077
here=tissue_dnase
base=enrichment/comparison/tissue_dnase
workers=24

fail() { echo "$*" >&2; exit 1; }
verify() { sha256sum --quiet -c "$here/SHA256SUMS"; }
select_run() {
    id=$1
    [[ $id =~ ^[0-9]{8}T[0-9]{6}_[0-9]+$ ]] || fail "Invalid run ID."
    out="$base/$id"
    jobs="$out/jobs.tsv"
}
existing_run() {
    [[ -n ${1:-} || -s $base/latest.txt ]] || fail "No submission found."
    select_run "${1:-$(cat "$base/latest.txt")}"
    [[ -s $out/basis.txt ]] || fail "Missing $out/basis.txt"
    basis=$(cat "$out/basis.txt")
    [[ $basis == fitted || $basis == global ]] || fail "Invalid MAF basis."
}
enqueue() {
    local stage=$1 hours=$2 dep=${3:-} answer
    local opts=() log="$out/logs/%x_%j.log"
    if [[ $stage == worker ]]; then
        opts+=("--array=1-$workers%8")
        log="$out/logs/%x_%A_%a.log"
    fi
    if [[ -n $dep ]]; then
        opts+=("--dependency=afterok:$dep" --kill-on-invalid-dep=yes)
    fi
    answer=$(sbatch --parsable --account=pi-dfreedman --partition=caslake \
        --job-name="td_$stage" --chdir="$(pwd -P)" --cpus-per-task=1 --mem=24G \
        --time="$hours:00:00" --output="$log" --error="$log" --export=ALL \
        "${opts[@]}" "$here/run.sh" _task "$id" "$stage")
    last=${answer##*$'\n'}
    last=${last%%;*}
    [[ $last =~ ^[0-9]+$ ]] || fail "Check sbatch response before retrying: $answer"
    printf '%s\t%s\n' "$stage" "$last" | tee -a "$jobs"
}
case "${1:-}" in
  submit|resume)
    [[ $# -le 2 ]] || fail "Unexpected arguments."
    verify
    if [[ $1 == submit ]]; then
        basis=${2:-fitted}
        [[ $basis == fitted || $basis == global ]] || fail "Choose fitted or global."
        select_run "$(date -u +%Y%m%dT%H%M%S)_$$"
        mkdir -p "$base"
        mkdir "$out"
        mkdir "$out/logs"
        cp "$here/SHA256SUMS" "$out/SHA256SUMS"
        echo "$basis" > "$out/basis.txt"
        echo "$id" > "$base/latest.txt"
        echo "Run $out  |  MAF $basis"
        enqueue pilot 02
        dep=$last
    else
        existing_run "${2:-}"
        [[ ! -e $out/review.zip ]] || fail "Review archive already present."
        [[ -s $out/pilot.ok && -s $jobs ]] || fail "No successful pilot. Check logs and use submit for a fresh run."
        cmp "$here/SHA256SUMS" "$out/SHA256SUMS"
        mkdir "$out/.resuming" || fail "Resume already in progress."
        trap 'rmdir "$out/.resuming"' EXIT
        active=$(squeue -h -u "${USER:?}" -o '%F') || fail "Cannot verify the queue."
        while read -r job; do
            if [[ -n $job ]] && grep -Fxq "$job" <(cut -f2 "$jobs"); then
                fail "Job $job still active. Wait for all jobs to finish."
            fi
        done <<< "$active"
        dep=
    fi
    enqueue worker 12 "$dep"
    enqueue report 04 "$last"
    echo "Monitor with bash $here/run.sh status $id"
    echo "When complete, sync $out/review.zip"
    ;;
  status|latest)
    existing_run "${2:-}"
    echo "Run $out  |  MAF $basis"
    shopt -s nullglob
    checkpoints=("$out"/checkpoints/[0-9]*.rds)
    echo "Gene checkpoints ${#checkpoints[@]} / 691"
    if [[ -s $jobs ]]; then
        cat "$jobs"
        sacct -X -j "$(cut -f2 "$jobs" | paste -sd, -)" \
            --format=JobID,JobName,State,ExitCode,Elapsed || echo "Accounting unavailable." >&2
    fi
    echo "Logs $out/logs"
    if [[ -s $out/review.zip ]]; then echo "Archive $out/review.zip"; fi
    ;;
  _task)
    cd "${SLURM_SUBMIT_DIR:?Submit from the susie_mix root}"
    existing_run "$2"
    cmp "$here/SHA256SUMS" "$out/SHA256SUMS"
    verify
    module load R/4.2.0
    module load gsl
    unset R_LIBS
    export R_LIBS_USER="$HOME/R/frozen_slider_001_R42"
    export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 BLIS_NUM_THREADS=1
    export SCAN_JOB_MEMORY_MIB=24576 SCAN_PLINK_MEMORY_MIB=18432
    export TMPDIR="${SLURM_TMPDIR:-${TMPDIR:-/tmp}}"
    case "$3" in
      pilot)
        Rscript --vanilla "$here/run.R" pilot "$out" "$workers" "$basis"
        echo "${SLURM_JOB_ID:?}" > "$out/pilot.ok"
        ;;
      worker)
        Rscript --vanilla "$here/run.R" worker "$out" "${SLURM_ARRAY_TASK_ID:?}"
        ;;
      report)
        Rscript --vanilla "$here/run.R" report "$out"
        python3 "$here/pack.py" "$out"
        ;;
      *) fail "Unknown job stage." ;;
    esac
    ;;
  *) fail "Use bash $here/run.sh submit [fitted|global], status [ID] or resume [ID]." ;;
esac
