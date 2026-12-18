source("script/analysis_slider_npmle_unimod/followup_pip.R")
source("script/analysis_slider_npmle_unimod/followup_enrichment.R")
data.table::setDTthreads(1)
make <- function(i) {
  r <- list(pip = cbind(additive = fp_edges, slider = rev(fp_edges)),
            method = "npmle", tissue = if (i %% 2) "Liver" else "Blood", locus = paste0("L",i))
  fp_count(r, list(binary = c(0, NA, 0, 0, 0, 1, 1), continuous = seq(.1,.7,.1),
                   absent = rep(NA_real_,7), zero = rep(0,7)))
}
counts <- data.table::rbindlist(lapply(1:8,make))
out <- fp_summarize(list(pip_loci = fp_collapse(counts, "locus"),
                         pip_tissues = fp_collapse(counts, "tissue")),
                    list(seed = 1729, bootstrap = 100))
b <- out$pip_contrasts[tissue == "All tissues" & annotation == "binary"]
stopifnot(nrow(b) == 7, identical(b$pip_bin, fp_bins), all(b$tested_slider == 8L),
          all(b$tested_additive == 8L), sum(b$measured_slider) == 48L, sum(b$measured_additive) == 48L,
          b$delta_fold[1] == 3, b$delta_fold[7] == -3, b$delta_low[1] == 3, b$delta_high[7] == -3,
          is.na(b$delta_fold[2]), is.na(b$delta_fold[6]), all(b$background_additive == 1/3),
          all(is.na(out$pip_contrasts[annotation %in% c("absent","zero")]$delta_fold)),
          !any(out$pip_contrasts$annotation == "continuous"),
          !out$pip_annotation_audit[annotation=="continuous"]$binary)
cat("PASS marginal PIP bins, paired locus bootstrap, baseline fractions and missingness\n")
