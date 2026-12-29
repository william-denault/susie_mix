#!/usr/bin/env Rscript
# Portable use from the extracted kit folder:
# Rscript --vanilla draw.R figures
# Project use from susie_mix:
# Rscript --vanilla script/plot/analysis/manuscript_summary.R 03
args <- commandArgs(TRUE)
local_kit <- file.exists("R/layout.R") && dir.exists("data/priors")
if(local_kit) {
  kit <- "."
  dest <- if(length(args)) args[1] else "figures"
} else {
  stopifnot(length(args)==1,grepl("^[[:alnum:]_-]+$",args[1]))
  root <- file.path("plot/analysis",paste0("manuscript_summary_",args[1]))
  kit <- file.path(root,"kit")
  dest <- file.path(root,"figures")
}
src <- file.path(kit,"data")
if(dir.exists(dest) && length(list.files(dest))) stop("Supply an empty output directory")
stopifnot(capabilities("cairo"),dir.exists(src))
dir.create(dest,showWarnings=FALSE,recursive=TRUE)
read_table <- function(key) read.csv(file.path(src,paste0(key,".csv")),stringsAsFactors=FALSE)
load_plots <- function(name) source(file.path(kit,"R",paste0(name,".R")),encoding="UTF-8",local=parent.frame())
write_plot <- function(name,w,h,draw,ps=9) {
  cairo_pdf(file.path(dest,paste0(name,".pdf")),width=w,height=h,pointsize=ps)
  on.exit(dev.off())
  force(draw)
  message("Wrote ",name)
  invisible(NULL)
}
for(f in c("priors","agreement","expression","sharing","design","layout")) load_plots(f)
weights <- read_table("priors/prior_weights")
bins <- read_table("expression/bins")
write_plot("gtex",7.7,11.22,plot_overview(weights,bins))
write_plot("prior_supplement",7.15,9.25,plot_prior_supplement(weights))
write_plot("agreement_cs_counts",7.2,5.9,plot_counts())
write_plot("agreement_enrichment",7.2,3.65,plot_agreement_enrichment(supplement=TRUE,top_margin=.5))
write_plot("expression_supplement",7.2,8.2,plot_expression_supplement(bins,
   read_table("expression/expression_bands"),read_table("expression/expression_supplement_curves")))
write_plot("sharing",7.15,8.65,plot_sharing_supplement())
load_plots("direction")
d <- read_table("direction/leads")
stopifnot(nrow(d)==25588L,sum(d$called)==1727L)
write_plot("lead_direction",7.2,8.3,s40_draw(d,s40_counts(d)$tissue),10)
load_plots("histogram")
write_plot("delta_distribution",7.2,5.3,plot_histograms(read_table("histogram")))
load_plots("distance")
read_set <- function(folder,keys) setNames(lapply(keys,function(k)read_table(file.path(folder,k))),keys)
write_plot("lead_distances",7.2,5.3,lead_plot(
    read_set("distance",c("slider","matched","nearest")),
    read_set("distance",c("lead_changes","tss"))))
load_plots("recurrence")
plot_lead_sharing(read_set("sharing",c("cs_recurrence","correlation_summary")),
                  file.path(dest,"lead_sharing_sensitivity.pdf"))
load_plots("mix")
render_mix18(file.path(src,"mix"),dest)
stopifnot(length(list.files(dest,pattern="[.]pdf$"))==13L)

