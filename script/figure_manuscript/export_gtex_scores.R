#!/usr/bin/env Rscript
# Run once from the susie_mix root on RCC. No donor data or fit objects exported.
# Rscript --vanilla script/figure_manuscript/export_gtex_scores.R
# Sync output/figure_manuscript/score_inputs/ to the laptop, then run build_all.R.
export_gtex_scores <- function(root="slider_fit_npmle_unimod/summaries",
                               out="output/figure_manuscript/score_inputs") {
  fields <- c("gene","tissue","cs","purity","cs_lfsr")
  load_one <- function(prior) {
    f <- file.path(root,prior,"delta_summary.rds")
    if (!file.exists(f)) stop("Missing ",f,". Run this export on RCC.")
    obj <- readRDS(f)
    stopifnot(isTRUE(obj$metadata$progress$complete), !NROW(obj$errors))
    d <- as.data.frame(obj$results)[fields]
    stopifnot(all(is.finite(d$purity)))
    d <- d[d$purity > .5, , drop=FALSE]
    stopifnot(nrow(d)>0, !anyNA(d), !anyDuplicated(d[c("gene","tissue","cs")]),
              all(is.finite(d$cs_lfsr) & d$cs_lfsr >= 0 & d$cs_lfsr <= 1))
    # Preserve the strict threshold decisions after serializing floating point values.
    d$purity <- sprintf("%.17g",d$purity)
    d$cs_lfsr <- sprintf("%.17g",d$cs_lfsr)
    d
  }
  priors <- c("npmle","unimodal")
  tables <- setNames(lapply(priors,load_one),priors)
  dir.create(out,recursive=TRUE,showWarnings=FALSE)
  for (p in priors) {
    d <- tables[[p]]
    file <- file.path(out,paste0(p,".csv"))
    write.csv(d,file,row.names=FALSE)
    readback <- read.csv(file)
    stopifnot(all(readback$purity > .5), nrow(readback)==nrow(d))
    for (cut in c(.01,.05,.10))
      stopifnot(all((readback$cs_lfsr < cut)==(as.numeric(d$cs_lfsr) < cut)))
    message(p, "   ",nrow(d)," high-purity CSs   ",sum(readback$cs_lfsr < .10),
            " with lfsr below 0.10")
  }
  message("Wrote both tables to ",normalizePath(out))
  invisible(tables)
}
if (sys.nframe()==0L) export_gtex_scores()
