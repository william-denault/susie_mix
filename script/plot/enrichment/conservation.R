#!/usr/bin/env Rscript
# Run from susie_mix with the analysis directory and a fresh plot directory.
args <- commandArgs(TRUE)
if (length(args)!=2L || file.exists(args[2])) stop("Use a table directory and a fresh plot directory")
src <- c("script/analysis_slider_npmle_unimod/enrichment_report/figures.R",
         "script/plot/functions/conservation.R","script/plot/enrichment/conservation.R")
for(f in src[1:2]) source(f)
files <- file.path(args[1],c("estimates.csv","members.csv","audit.csv"))
dat <- lapply(files,read.csv,stringsAsFactors=FALSE)
stopifnot(dir.create(args[2],recursive=TRUE),capabilities("cairo"))
draw <- function(p) pc_page(dat[[1]],dat[[2]],dat[[3]],p)
methods <- c("npmle","unimodal")
pdf(file.path(args[2],"conservation.pdf"),width=12.6,height=8.6,useDingbats=FALSE)
for(p in methods) draw(p)
invisible(dev.off())
for(p in methods) {
  png(file.path(args[2],paste0(p,".png")),width=12.6,height=8.6,units="in",res=175,type="cairo")
  draw(p)
  invisible(dev.off())
}
writeLines(c(R.version.string,readLines(file.path(args[1],"provenance.txt"),n=2),
             paste(tools::md5sum(c(src,files)),c(src,files))),file.path(args[2],"figure_sources.txt"))
