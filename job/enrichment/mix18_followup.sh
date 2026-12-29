#!/usr/bin/env bash
# Invoke from the susie_mix project root.
set -eo pipefail
umask 077
here=mix18_followup
export MIX18_KEY=${MIX18_KEY:-775a3f3063e2bd32a134ce74390bf8ff}
[[ $MIX18_KEY =~ ^[0-9a-f]{32}$ ]] || exit 2
base=enrichment/comparison/mix18_followup/$MIX18_KEY
parent=enrichment/comparison/mix18_segdup/$MIX18_KEY
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
workers=32
check_release() {
    sha256sum --quiet -c "$here/SHA256SUMS"
    sha256sum --quiet -c enrich_segdup/SHA256SUMS
}
run_followup_r() {
    module load R/4.2.0
    module load gsl
    if [[ -n ${SLURM_TMPDIR:-} ]]; then export TMPDIR="$SLURM_TMPDIR"; fi
    Rscript --vanilla "$here/driver.R" "$@"
}
select_run() {
    id=$1
    [[ $id =~ ^[0-9]{8}T[0-9]{6}_[0-9]+$ ]] || { echo "Invalid run ID" >&2; exit 2; }
    root="$base/$id"
}
submit() {
    local tag=$1 hours=$2 mem=$3 depend=$4 result
    local flags=()
    if [[ -n $depend ]]; then
        flags+=(--dependency="afterok:$depend" --kill-on-invalid-dep=yes)
    fi
    if [[ $tag == worker ]]; then flags+=(--array="1-$workers%5"); fi
    result=$(sbatch --parsable --account="${MIX_ACCOUNT:-pi-dfreedman}" --partition=caslake \
      --chdir="$(pwd -P)" --job-name="mf_$tag" --cpus-per-task=2 --mem="$mem" --time="$hours:00:00" \
      --output="$root/logs/%x_%A_%a.log" --export=ALL "${flags[@]}" "$here/run.sh" _task "$id" "$tag")
    last=${result%%;*}
    [[ $last =~ ^[0-9]+$ ]] || { echo "Invalid sbatch reply $result" >&2; exit 1; }
    printf "%s\t%s\n" "$tag" "$last" | tee -a "$root/jobs.tsv"
}
case "${1:-}" in
  preflight)
    check_release
    run_followup_r preflight
    ;;
  start|resume)
    check_release
    run_followup_r preflight
    if [[ $1 == start ]]; then
        dep=${2:-}
        if [[ -n $dep ]]; then
            [[ $dep =~ ^[0-9]+$ ]] || { echo "Expected mx18report job number" >&2; exit 2; }
            name=$(squeue -h -j "$dep" -o "%j" 2>/dev/null || true)
            if [[ $name != mx18report ]]; then
                echo "Use the running mx18report job ID. If complete, start without an ID." >&2
                exit 1
            fi
        elif [[ ! -s $parent/review.zip ]]; then
            echo "Wait for the full four-method report or supply its mx18report job ID." >&2
            exit 1
        fi
        select_run "$(date -u +%Y%m%dT%H%M%S)_$$"
        mkdir -p "$base"
        mkdir "$root"
        mkdir -p "$root/logs" "$root/cache" "$root/tables/audit"
        cp "$here/SHA256SUMS" "$here/README.md" "$root/tables/audit/"
        echo "$id" > "$base/latest.txt"
        echo "Run $root"
        submit prepare 04 48G "$dep"
        ready=$last
    else
        select_run "${2:?Use resume RUN_ID}"
        [[ ! -e $root/review.zip && -s $root/cache/plan.rds ]] || {
            echo "Resume needs an incomplete prepared run. Use start for a fresh plan." >&2; exit 1; }
        cmp "$here/SHA256SUMS" "$root/tables/audit/SHA256SUMS"
        ids=$(cut -f2 "$root/jobs.tsv" | paste -sd, -)
        active=$(squeue -h -u "$USER" -o '%F' | grep -Fx -f <(echo "$ids" | tr ',' '\n') || true)
        [[ -z $active ]] || { echo "Jobs still active." >&2; exit 1; }
        ready=
    fi
    submit cs 12 48G "$ready"; cs=$last
    submit recurrence 08 48G "$ready"; recurrence=$last
    submit pilot 02 32G "$ready"
    submit worker 23 32G "$last"
    submit coloc 06 48G "$last"
    submit pack 02 8G "$cs:$recurrence:$last"
    echo "After success, transfer $root/review.zip"
    ;;
  status)
    select_run "${2:-$(cat "$base/latest.txt")}"
    echo "$root"
    cat "$root/jobs.tsv"
    sacct -X -j "$(cut -f2 "$root/jobs.tsv" | paste -sd, -)" \
       --format=JobID,JobName,State,ExitCode,Elapsed
    if [[ -s $root/review.zip ]]; then echo "Ready $root/review.zip"; fi
    ;;
  _task)
    select_run "$2"
    check_release
    cmp "$here/SHA256SUMS" "$root/tables/audit/SHA256SUMS"
    case "$3" in
      prepare) run_followup_r prepare "$root" "$workers" ;;
      worker) run_followup_r worker "$root" "${SLURM_ARRAY_TASK_ID:?}" ;;
      cs|recurrence|pilot|coloc) run_followup_r "$3" "$root" ;;
      pack) python3 "$here/pack.py" "$root" ;;
      *) exit 2 ;;
    esac
    ;;
  *) echo "Usage: bash $here/run.sh preflight | start [mx18report_ID] | status [RUN_ID] | resume RUN_ID" >&2; exit 2 ;;
esac
