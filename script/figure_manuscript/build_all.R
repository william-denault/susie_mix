#!/usr/bin/env Rscript
# Rscript --vanilla script/figure_manuscript/build_all.R
# Optionally append a path to a Slider_GTeX checkout to update its figures.
# Run from susie_mix. No argument writes ONLY inside output/figure_manuscript.
source("script/figure_manuscript/06_gtex_figure.R")
source("script/figure_manuscript/05_enrichment_sensitivity.R")
source("script/figure_manuscript/07_gene_and_lead_checks.R")
source("script/figure_manuscript/08_s40_npmle.R")
source("script/figure_manuscript/09_direction_stress.R")

# Collect the manuscript PDFs in a flat directory.
collect_gtex_pdfs <- function(destination=file.path(fig_out,"figures")) {
  files <- c("gtex.pdf", "priors/prior_supplement.pdf",
             "agreement/agreement_cs_counts.pdf", "agreement/agreement_enrichment.pdf",
             "expression/expression_supplement.pdf", "sharing/sharing.pdf",
             "direction/lead_direction.pdf", "direction/direction_stress.pdf")
  dir.create(destination, recursive=TRUE, showWarnings=FALSE)
  src <- file.path(fig_out,files)
  stopifnot(all(file.copy(src,destination,overwrite=TRUE)))
  stopifnot(all(tools::md5sum(src)==tools::md5sum(file.path(destination,basename(files)))))
  message(length(files)," checked manuscript PDFs in ",normalizePath(destination))
}

build_all <- function(paper=NULL) {
  stopifnot(capabilities("cairo"))
  if (!file.exists(s40_default()))
    stop("S40 requires the NPMLE lead export. See script/figure_manuscript/README_s40.md")
  save_prior_figures()
  make_agreement_tables()
  make_agreement_figures()
  build_expression()
  sharing_tables()
  render_sharing()
  run_enrichment_sensitivity()
  gene_and_lead_checks()
  build_s40_npmle(out=file.path(fig_out,"direction"))
  build_stress_pilot()
  save_gtex()
  collect_gtex_pdfs()
  if (!is.null(paper)) {
    stopifnot(file.exists(file.path(paper,"results/3_genome_wide_application.tex")))
    collect_gtex_pdfs(file.path(paper,"figures/gtex"))
  }
}
if (sys.nframe()==0L) {
  args <- commandArgs(trailingOnly=TRUE)
  stopifnot(length(args)<=1L)
  build_all(if(length(args)) args[1] else NULL)
}
