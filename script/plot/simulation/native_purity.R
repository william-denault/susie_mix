#!/usr/bin/env Rscript
# Historical simulation with coding-first MIX sets.
source("script/plot/functions/purity_gain.R")
native_purity_plot <- function(path="summary/simulation/native_purity/pooled.csv",
                               out="plot/simulation/small_delta/native_purity.png") {
  d <- read.csv(path)
  stopifnot(all(d$datasets==49600),all(d$n_truth==126400))
  dir.create(dirname(out),recursive=TRUE,showWarnings=FALSE)
  png(out,width=1750,height=1070,res=170,pointsize=12,bg="white")
  on.exit(dev.off())
  plot_purity_gain(d, footer="Each model uses its own predictor coding for purity. MIX selects coding columns first.")
  invisible(out)
}
if (sys.nframe()==0L) native_purity_plot()
