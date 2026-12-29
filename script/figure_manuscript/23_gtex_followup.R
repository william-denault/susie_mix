#!/usr/bin/env Rscript
# Rebuild Supplementary Figures 42–47 from local exports, preserving earlier runs.
# Rscript --vanilla --encoding=UTF-8 script/figure_manuscript/23_gtex_followup.R review_02

build_followup <- function(id) {
  stopifnot(length(id)==1L,grepl("^[A-Za-z0-9][A-Za-z0-9_-]*$",id),
            capabilities("cairo"),requireNamespace("data.table",quietly=TRUE))
  tab <- file.path("summary/analysis",paste0("gtex_figures_",id))
  fig <- file.path("output/figure_manuscript/figures",paste0("gtex_figures_",id))
  if (file.exists(tab) || file.exists(fig)) stop("Supply a new run identifier.")
  scripts <- file.path("script/figure_manuscript",c("19_delta_distribution.R",
    "20_mix18_followup.R","21_lead_sharing.R","22_lead_distance.R"))
  # Isolate the plotting functions and their palettes.
  parts <- lapply(scripts,function(path) {
    env <- new.env(parent=globalenv())
    source(path,local=env,encoding="UTF-8")
    env
  })
  dir.create(tab,recursive=TRUE)
  dir.create(fig,recursive=TRUE)
  parts[[1]]$fig <- fig
  parts[[1]]$tab <- tab
  local({
    h <- get_hist()
    x <- rbindlist(lapply(names(priors),expression_halves))
    stopifnot(all(x[max_zero==1,tissues_higher]==27))
    fwrite(h,file.path(tab,"histogram.csv"))
    fwrite(x,file.path(tab,"expression_halves.csv"))
    render(h,x)
  },envir=parts[[1]])
  parts[[2]]$render_mix18(output=fig)
  parts[[3]]$run_lead_sharing(file.path(tab,"sharing"),
                              file.path(fig,"lead_sharing_sensitivity.pdf"))
  parts[[4]]$lead_distance_report(file.path(tab,"distance"),
                                 file.path(fig,"lead_distances.pdf"))
  names <- c("delta_distribution","lead_distances","mix18_comparison",
             "lead_sharing_sensitivity","mix18_enrichment","mix18_coloc")
  files <- file.path(fig,paste0(names,".pdf"))
  stopifnot(all(file.exists(files)),all(file.size(files)>1000))
  write.csv(data.frame(figure=paste0("S",42:47),file=basename(files),
            md5=unname(tools::md5sum(files))),file.path(fig,"figures.csv"),row.names=FALSE)
  inputs <- c(scripts,"script/figure_manuscript/23_gtex_followup.R",
              list.files(parts[[2]]$review_dir,pattern="[.]csv$",full.names=TRUE),
              file.path("output/slider_expression",c("npmle","unimodal"),"gene_tissue.csv"))
  write.csv(data.frame(file=inputs,md5=unname(tools::md5sum(inputs))),
            file.path(tab,"sources.csv"),row.names=FALSE)
  writeLines(capture.output(sessionInfo()),file.path(tab,"session.txt"))
  message("S42–S47 in ",fig,"\nSource tables in ",tab)
}
if (sys.nframe()==0L) build_followup(commandArgs(TRUE))
