#!/usr/bin/env bash
set -euo pipefail
root=$1
code=$2
envdir="$code/environment"
mkdir -p "$envdir"
previous="/scratch/midway3/wdenault/slider_prior_informed_midway3_packages_2026-11-17_baseline"

# Probe the previously built private environment in a fresh R process.
if [[ -f "$previous/PRIVATE_PACKAGES_PASS.txt" ]] &&
   Rscript --vanilla "$code/environment.R" probe "$root" "$code" "$previous/r_library" \
     > "$envdir/reuse_probe.log" 2>&1; then
    echo "Reusing validated private slider library: $previous/r_library"
else
    echo "Building pinned packages in the repair's own private library."
    Rscript --vanilla "$code/environment.R" model "$root" "$code" "$envdir/r_library"
    mkdir -p "$envdir/r_library" "$envdir/build_tmp"
    R_LIBS="$envdir/r_library" R_LIBS_USER="$envdir/r_library" \
      R_MAKEVARS_USER="$code/Makevars.empty" MAKEFLAGS=-j2 TMPDIR="$envdir/build_tmp" \
      Rscript --vanilla "$code/install_packages.R" "$code" "$envdir"
    # No private R_LIBS here: load the cached scan's system data.table first.
    Rscript --vanilla "$code/environment.R" probe "$root" "$code" "$envdir/r_library"
fi
