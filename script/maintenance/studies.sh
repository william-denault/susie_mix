#!/usr/bin/env bash
# Use this script from the original project root after extracting rcc_update.zip.
set -eo pipefail
umask 077
phase=${1:-preflight}
case "$phase" in
  preflight|pilot|full) ;;
  *) echo "Usage: bash rcc_layout/studies.sh preflight|pilot|full" >&2; exit 2 ;;
esac
if [[ ! -f delta_mix_snp/run.R || ! -f enrich_mix18/run.sh ]]; then
  echo "Extract the combined rcc_update.zip in the original susie_mix root." >&2
  exit 1
fi
sha256sum --quiet -c rcc_layout/SHA256SUMS
sim() (
  module load R/4.2.0
  module load gsl
  unset R_LIBS
  export R_LIBS_USER="$HOME/R/frozen_slider_001_R42"
  Rscript --vanilla delta_mix_snp/run.R "$1"
)
if [[ "$phase" != full ]]; then
  sim preflight
  bash enrich_mix18/run.sh preflight
  if [[ "$phase" == preflight ]]; then exit 0; fi
fi
echo "Starting simulation $phase"
sim "$phase"
echo "Starting enrichment $phase"
bash enrich_mix18/run.sh "$phase"
