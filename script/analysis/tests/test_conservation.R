# Run from susie_mix. Optional first argument is the local conservation output.
source("script/analysis/slider/conservation.R")
x <- data.table(gene=letters[1:7],tissue="T",cs="L1",component=1L,coverage=1,
                cs_lfsr=c(rep(NA_real_,5),.1,.05),pneg=c(rep(NA_real_,5),.9,0),
                ppos=c(rep(NA_real_,5),0,.95))
m <- x[1:5,..de_key]
m[,':='(snp="s",alpha=c(.99,1,.4,1,1),lfsr=c(.06,.07,.07,.1,NA_real_),
        status=c(rep("ok",4),"forced_delta_zero"),
        direction=c("negative","positive","negative","negative",NA_character_))]
t <- pc_bounds(copy(x),m)
stopifnot(identical(pc_classify(t,.1)$group,
          c("negative","positive","unknown","unknown","other","other","positive")),
          all(pc_classify(t,.05)$group=="other"),
          inherits(try(pc_bounds(x,rbind(m,m[1])),silent=TRUE),"try-error"))
# Verify that the contrast, interval, unit counts and block counts change sides together.
z <- data.table(locus=letters[1:5],group=c("negative","negative","positive","positive","positive"),
                annotation=pc_track,value=c(.4,.8,.6,.2,.5),baseline=.1,gene=letters[1:5])
pos <- de_summary(z,"npmle","test","cs","excess")[comparator=="negative"]
neg <- pc_est(z,"npmle","test",.1,"complete","full")[comparator=="positive"]
stopifnot(nrow(neg)==1,neg$estimate_pp==-pos$estimate_pp,abs(neg$high_pp+pos$low_pp)<1e-8,
          abs(neg$low_pp+pos$high_pp)<1e-8,neg$units==2,neg$reference_units==3,
          neg$blocks==2,neg$reference_blocks==3,neg$genes==2)
args <- commandArgs(TRUE)
if(length(args)) {
  loadtab <- function(n) fread(file.path(args[1],paste0(n,".csv")))
  a <- loadtab("audit")
  e <- loadtab("estimates")
  s <- loadtab("members")
  ref <- fread("output/figure_manuscript/agreement/agreement_cs_details.csv")
  old <- "enrichment/comparison/delta_8f79c76c_20261222_01"
  check_old <- function(current,name,pop) {
    prev <- fread(file.path(old,paste0(name,"_estimates.csv")))[
      annotation==pc_track & population==pop & is.na(comparator)]
    v <- current[lfsr_cutoff==.05 & is.na(comparator)]
    w <- merge(v,prev,by=c("method","analysis_unit","group"))
    stopifnot(nrow(w)==nrow(v),nrow(w)>0,all(w$units.x==w$units.y),
              all(abs(w$estimate_pp.x-w$estimate_pp.y)<1e-7),
              isTRUE(all.equal(w$low_pp.x,w$low_pp.y,tolerance=1e-7)),
              isTRUE(all.equal(w$high_pp.x,w$high_pp.y,tolerance=1e-7)))
  }
  check_old(e[population=="all_resolved"],"cs","comparable")
  check_old(s[population=="recurrent"],"member","full")
  for (p in c("npmle","unimodal")) {
    f <- ref[method==p]
    b <- a[method==p & lfsr_cutoff==.1]
    stopifnot(sum(b$n)==nrow(f),b[group=="unknown",n]==sum(is.na(f$lt10)),
              b[group=="other",n]==sum(!f$lt10,na.rm=TRUE),
              b[group %in% c("positive","negative"),sum(n)]==sum(f$lt10,na.rm=TRUE))
  }
  d <- e[method=="npmle"&lfsr_cutoff==.1&comparator=="positive"]
  h <- loadtab("locus")[method=="npmle"&lfsr_cutoff==.1&locus==pc_hot]
  stopifnot(d[population=="all_resolved",units]==788,d[population=="all_resolved",reference_units]==1088,
            h$n==26,h$tissues==19,h$lead=="chr2_48595242_G_A_b38",
            abs(d[population=="without_chr2_48",estimate_pp]-.30385)<.0001,
            abs(d[population=="one_per_block",estimate_pp])<.01)
  u <- s[method=="npmle"&lfsr_cutoff==.1&analysis_unit=="unique_snp"&is.na(comparator)]
  stopifnot(u[population=="recurrent"&group!="any",sum(units)]==101461,
            u[population=="recurrent"&group=="negative",round(mean_value*units)]==56,
            u[population=="ever_lead"&group=="positive",round(mean_value*units)]==31)
}
message("PASS conservation sign bounds, strict thresholds, denominators and bootstrap contrasts")
