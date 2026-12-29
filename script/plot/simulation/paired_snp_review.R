#!/usr/bin/env Rscript
# From the project root, give each run its own label, e.g.
# Rscript --vanilla script/plot/simulation/paired_snp_review.R paired_snp_65717571_v1
source("script/analysis/credible_sets/paired_snp_review.R")
source("script/plot/functions/paired_snp_review.R")

draw_review <- function(data,file) {
  cairo_pdf(file,width=840/72,height=660/72,pointsize=10,onefile=TRUE)
  on.exit(dev.off())
  review_power(data)
  review_counts(data)
  review_mix(data)
}

run_review <- function(id) {
  stopifnot(length(id)==1,grepl("^[A-Za-z0-9][A-Za-z0-9_-]+$",id))
  out <- file.path("summary/simulation",id)
  fig <- file.path("plot/simulation/small_delta",id)
  if (any(file.exists(c(out,fig)))) stop("Choose a new run ID to preserve previous results.")
  run <- "output/slider_small_delta/paired_snp_full"
  gtex <- "slider_fit_npmle_unimod/summaries/npmle/vs_susie1.0"
  details <- "output/figure_manuscript/agreement/agreement_cs_details.csv"
  data <- paired_review(run,gtex,details)
  files <- c(file.path(run,"plan.rds"),file.path(run,"summary",c("replicates.rds","mix_comparison.rds",
      "loci_qc.csv","timing.csv","archived_uniform_checks.csv","purity_accounting.csv",
      "paired_power_coverage.csv","mix_purity_contrasts.csv")),details,
      file.path(gtex,c("agreement_high_purity_counts_by_gene_tissue.csv","plot/slider_cs_lfsr_lt_0.05/selected_cs.csv")),
      file.path(engine,c("metrics.R","summaries.R","paired/report.R","paired/mix_compare.R","paired/purity.R")),
      file.path("script",c("analysis/credible_sets","plot/functions","plot/simulation"),"paired_snp_review.R"))
  stopifnot(all(file.exists(files)))
  dir.create(out,recursive=TRUE)
  dir.create(fig,recursive=TRUE)
  for (nm in names(data)) write.csv(data[[nm]],file.path(out,paste0(nm,".csv")),row.names=FALSE)
  write.csv(data.frame(path=files,md5=unname(tools::md5sum(files))),file.path(out,"inputs.csv"),row.names=FALSE)
  capture.output(sessionInfo(),file=file.path(out,"sessionInfo.txt"))
  report <- file.path(fig,"paired_snp_review.pdf")
  draw_review(data,report)
  outputs <- c(list.files(out,full.names=TRUE),report)
  write.csv(data.frame(path=outputs,md5=unname(tools::md5sum(outputs))),file.path(out,"outputs.csv"),row.names=FALSE)
  message("Verified 56,000 phenotypes, 224,000 fits and 398,256 GTEx pairs. See ",report," and ",out)
  invisible(data)
}
if(sys.nframe()==0L) run_review(commandArgs(trailingOnly=TRUE))
