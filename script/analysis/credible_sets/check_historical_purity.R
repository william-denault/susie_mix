source("script/analysis/credible_sets/historical_purity.R")
hp_check <- function(y) {
  stopifnot(nrow(y)==8370L, !anyDuplicated(y[c("scenario","k","pve","method","cut")]),
    all(y$covered+y$uncovered==y$sets),all(y$set_diff==y$covered_diff+y$uncovered_diff),
    all(y$blocks==200), all(y$recovered<=y$causal),
    max(abs(y$power-y$recovered/y$causal*100))<1e-8,
    max(abs(y$coverage-y$covered/y$sets*100))<1e-8,
    max(abs(y$gain-y$recovered_diff/y$causal*100))<1e-8,
    all(is.na(y$share)==(y$method=="mix")),!any(y$method=="mix" & y$cut=="none"))
  check <- function(b,m,pooled=FALSE) {
    if(pooled) b$k <- b$pve <- "all" else b$pve <- round(100*b$pve)
    x <- subset(y,method==m & cut!="none"& !scenario %in% c("nonzero","full") &
       (k=="all")==pooled & (pve=="all")==pooled)
    for(meas in c("power","coverage")) {
      d <- b[b$metric==meas,]
      j <- match(paste(x$scenario,x$k,x$pve,x$cut),paste(d$scenario,d$k,d$pve,round(100*d$purity_gt)))
      num <- if(meas=="power") x$recovered else x$covered
      den <- if(meas=="power") x$causal else x$sets
      stopifnot(length(j)==nrow(d),!anyNA(j),!anyDuplicated(j),
                all(num==d$numerator[j]),all(den==d$denominator[j]))
      if(meas=="power" && m!="additive")
        stopifnot(max(abs(x$gain_lo-100*d$diff_lo[j]))<1e-8,
                  max(abs(x$gain_hi-100*d$diff_hi[j]))<1e-8)
    }
  }
  for (i in 5:8) {
    b <- read.csv(hp_files[i])
    check(subset(b,method=="slider"),if(i%%2)"npmle" else "uniform",i>6)
    check(subset(b,method=="additive"),"additive",i>6)
  }
  check(subset(read.csv(hp_files[4]),method=="mix_coding_native"),"mix",TRUE)
  ctrl <- read.csv(hp_files[3])
  ctrl$method[ctrl$method=="slider"] <- "npmle"
  for(t in c("none","50")) {
    x <- subset(y,k=="all"&pve=="all"&cut==t&method!="mix"&!scenario %in% c("nonzero","full"))
    j <- match(paste(x$scenario,x$method),paste(ctrl$scenario,ctrl$method))
    name <- if(t=="none") "all_" else "native_"
    stopifnot(!anyNA(j),length(j)==nrow(ctrl),all(x$sets==ctrl[[paste0(name,"n_cs")]][j]),
            all(x$covered==ctrl[[paste0(name,"covered")]][j]),
            all(x$recovered==ctrl[[paste0(name,"recovered")]][j]))
  }
  # Pool the actual counts and separately validate all three partitions.
  cols <- c("datasets","causal","sets","covered","recovered","more","fewer")
  pool <- function(parts,sums,axis) {
    id <- function(x)do.call(paste,x[setdiff(c("scenario","k","pve","method","cut"),axis)])
    mat <- rowsum(as.matrix(parts[cols]),id(parts))
    stopifnot(setequal(rownames(mat),id(sums)),all(mat[id(sums),]==as.matrix(sums[cols])))
  }
  pool(subset(y,k!="all"),subset(y,k=="all"),"k")
  pool(subset(y,pve!="all"),subset(y,pve=="all"),"pve")
  pool(subset(y,!scenario %in% c("full","nonzero")),subset(y,scenario=="full"),"scenario")
  pool(subset(y,!scenario %in% c("full","nonzero","0.00")),subset(y,scenario=="nonzero"),"scenario")
  h <- subset(y,k=="all" & pve=="all" & method=="npmle" & scenario=="0.00" & cut=="50")
  stopifnot(nrow(h)==1,h$causal==16000,h$sets==12127,h$gained==96,h$lost==132,
    h$covered_diff== -26,h$uncovered_diff==32,h$recovered_diff== -36,
    abs(h$gain+.225)<1e-8,abs(h$change+.3375)<1e-8)
  # Reproduce the historical 49,600-phenotype summary separately.
  m <- subset(y,k=="all" & pve=="all" & scenario=="nonzero" & cut=="90")
  stopifnot(all(m$datasets==49600),m$recovered[m$method=="mix"]==57800,
            m$recovered[m$method=="uniform"]==68509,m$recovered[m$method=="additive"]==60928)
  message("Passed historical, additive, pooled, per-K and per-PVE controls.")
  invisible(TRUE)
}
if(sys.nframe()==0L) {
  arg <- commandArgs(TRUE)
  stopifnot(length(arg)==1,grepl("^[A-Za-z0-9_-]+$",arg))
  out <- file.path("summary/simulation",arg)
  x <- read.csv(file.path(out,"manifest.csv"))
  stopifnot(all(tools::md5sum(x$file)==x$md5))
  hp_check(read.csv(file.path(out,"estimates.csv")))
}
