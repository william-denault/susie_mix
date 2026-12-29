#!/usr/bin/env Rscript
# Run after script/enrichment/mix18/local_cs_audit.R.
source("script/plot/functions/segdup_gain.R")
data_dir <- "enrichment/comparison/mix18/segdup_local"
plot_dir <- "plot/enrichment/segdup"
dir.create(plot_dir,showWarnings=FALSE,recursive=TRUE)
flags <- data.table::fread(file.path(data_dir,"cs_flags.csv"),data.table=FALSE)
stopifnot(!anyNA(flags),all(flags$purity>.5))
compare <- function(f) {
  methods <- c("additive","npmle","unimodal")
  n <- match(f$method,methods)
  a <- tabulate(n,3L)
  b <- tabulate(n[!f$any_segdup],3L)
  stopifnot(a[1]>0,b[1]>0)
  data.frame(prior=methods[-1],original_additive=a[1],original_slider=a[-1],
             clean_additive=b[1],clean_slider=b[-1],before_pct=100*(a[-1]/a[1]-1),
             after_pct=100*(b[-1]/b[1]-1))
}
# Strict cutoffs use the numeric precision of the exported agreement table.
cuts <- c(.5,.6,.7,.8,.9,.95,.99)
gain <- do.call(rbind,lapply(cuts,function(t) data.frame(purity_gt=t,compare(flags[flags$purity>t,]))))
tissues <- do.call(rbind,lapply(sort(unique(flags$tissue)),function(s)
                    data.frame(tissue=s,compare(flags[flags$tissue==s,]))))
stopifnot(all(gain$clean_additive[1:2]==18317L),all(gain$clean_slider[1:2]==c(19833L,19827L)),
          nrow(tissues)==54,all(tissues$after_pct>0))
data.table::fwrite(gain,file.path(data_dir,"purity_thresholds.csv"))
data.table::fwrite(tissues,file.path(data_dir,"tissue_gains.csv"))
file <- file.path(plot_dir,"segdup_gain")
png(paste0(file,".png"),width=10,height=7.75,units="in",res=200,pointsize=10,type="cairo")
plot_segdup_gain(gain,tissues)
invisible(dev.off())
pdf(paste0(file,".pdf"),width=10,height=7.75,pointsize=10,useDingbats=FALSE)
plot_segdup_gain(gain,tissues)
invisible(dev.off())
