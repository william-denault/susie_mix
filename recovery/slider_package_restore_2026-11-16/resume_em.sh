#!/bin/bash
# For a later inspected resume after this package repair completed.
set -euo pipefail
branch=/project2/mstephens/wdenault/susie_mix/workflows/slider_online_015_025
test -f "$branch/repairs/package_restore_2026-11-16/CONTINUED.json"
module load R/4.2.0
export R_LIBS="$branch/r_library/susieR_0.16.6_R4.2"
export R_LIBS_USER="$R_LIBS:/home/wdenault/R/x86_64-pc-linux-gnu-library/4.2"
Rscript --vanilla - "$branch" <<'RS'
b <- commandArgs(TRUE)[1]
m <- readRDS(file.path(b,"model.rds"))
p <- names(m$packages)
actual <- setNames(vapply(p,function(x)as.character(packageVersion(x)),character(1)),p)
stopifnot(identical(m$packages,actual),
          normalizePath(find.package("susieR"))==normalizePath(file.path(b,"r_library/susieR_0.16.6_R4.2/susieR")))
RS
bash "$branch/code/start.sh" --resume
