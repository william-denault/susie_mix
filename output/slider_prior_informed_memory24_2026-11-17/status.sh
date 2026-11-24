#!/bin/bash
set -euo pipefail
branch=/project2/mstephens/wdenault/susie_mix/workflows/slider_prior_informed_em
python3 "$branch/code/minibatch.py" status "$branch"
echo 'Worker memory requests (MiB or displayed suffix):'
squeue --array --noheader --user "$USER" --format='%100j|%T|%m' |
  awk -F'|' '$1 ~ /^slide_informed_f_/ {gsub(/ +$/, "", $1); print}' | sort | uniq -c
