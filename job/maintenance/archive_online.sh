#!/usr/bin/env bash
# From the RCC susie_mix root. One worker, one round at a time.
set -euo pipefail
umask 077
base=job/maintenance
if [[ ! -f "$base/archive_online.py" || ! -f results_slide_prior_em/iteration_summary.csv ]]; then
  echo "Start from the original susie_mix project root with the online EM ledger." >&2
  exit 1
fi
case "${1:-}" in
  pilot|full)
    # The same job name and singleton dependency serialize pilot and full submissions.
    for d in archive archive/em archive/em/online_history archive/em/online_history/logs; do
      if [[ -L "$d" ]]; then echo "Refusing linked path $d" >&2; exit 1; fi
      mkdir -p "$d"
    done
    sbatch --parsable --job-name=archive_em_old --dependency=singleton \
      --account="${ARCHIVE_ACCOUNT:-pi-dfreedman}" --partition=caslake --qos=caslake \
      --nodes=1 --ntasks=1 --cpus-per-task=1 --mem=4G --time=12:00:00 \
      --chdir="$(pwd -P)" --output=archive/em/online_history/logs/%x_%j.log \
      "$base/archive_online.sh" worker "$1"
    ;;
  worker)
    : "${SLURM_JOB_ID:?This stage requires a Slurm allocation}"
    exec python3 -u "$base/archive_online.py" "${2:?missing scope}"
    ;;
  *) echo "Usage: bash $base/archive_online.sh pilot|full" >&2; exit 2 ;;
esac
