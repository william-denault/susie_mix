#!/usr/bin/env bash
set -euo pipefail
root=$1
repair=$2
envdir="$root/environment"
lib="$envdir/r_library"
Rscript --vanilla "$repair/check_dependencies.R" "$root"
mkdir -p "$repair/build_tmp"
R_LIBS="$lib" R_LIBS_USER="$lib" R_MAKEVARS_USER="$root/code/Makevars.empty" \
  MAKEFLAGS=-j2 TMPDIR="$repair/build_tmp" \
  R CMD INSTALL --no-multiarch --library="$lib" "$repair/source/susieRSlidePrior_0.3.0.tar.gz" \
  > "$repair/logs/slider_install.log" 2>&1
# Fresh process, with the original module's data.table loaded before private libs.
Rscript --vanilla "$root/code/environment.R" probe "$root" "$root/code" "$lib" \
  > "$repair/logs/slider_probe.log" 2>&1
