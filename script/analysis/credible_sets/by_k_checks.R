# Compare independently saved summaries and check that pooling preserves counts.
source("script/analysis/credible_sets/by_k_purity.R")
bk_verify <- function(z) {
  stopifnot(!anyDuplicated(z[c("study","rule","view","effect","k","pve","method","cut")]),
    all(z$covered<=z$sets),all(z$recovered<=z$causal),all(z$recovered<=z$base_recovered),
    all((z$sets==0)==is.na(z$coverage)),all(z$no_cs<=z$replicates),
    max(abs(z$power-100*z$recovered/z$causal))<1e-8,
    max(abs(z$coverage-100*z$covered/z$sets),na.rm=TRUE)<1e-8,
    max(abs(z$retained-100*z$recovered/z$base_recovered),na.rm=TRUE)<1e-8)
  counts <- c("replicates","causal","sets","covered","recovered","base_recovered","no_cs")
  keys <- c("study","rule","view","effect","k","pve","method","cut")
  check_pool <- function(parts,pooled,key) {
    id <- function(d) do.call(paste,d[key])
    s <- rowsum(as.matrix(parts[counts]),id(parts))
    stopifnot(!anyDuplicated(id(pooled)),setequal(rownames(s),id(pooled)),
              all(s[id(pooled),]==as.matrix(pooled[counts])))
  }
  check_pool(subset(z,k!="pooled"),subset(z,k=="pooled"),setdiff(keys,"k"))
  check_pool(subset(z,pve %in% c("10","20","30","40")),subset(z,pve=="pooled"),setdiff(keys,"pve"))
  check_pool(subset(z,view=="magnitude"),subset(z,view=="all"),setdiff(keys,c("view","effect")))
  pieces <- subset(z,view %in% c("signed","opposite"))
  pieces$effect <- sub("^-","",pieces$effect)
  check_pool(pieces,subset(z,view=="magnitude" & effect!="mixed"),setdiff(keys,"view"))

  # Historical K=1 explorer, all cuts, signs, PVE levels and methods.
  a <- read.csv(bk_k1)
  a$effect <- sprintf("%.2f",a$delta)
  x <- subset(z,k=="1" & view %in% c("signed","magnitude"))
  id <- function(d) do.call(paste,d[setdiff(keys,"k")])
  j <- match(id(x),id(a))
  stopifnot(length(j)==nrow(a),!anyNA(j),!anyDuplicated(j),
    all(x$causal==a$replicates[j]),all(x$recovered==a$recovered[j]),
    all(x$sets==a$sets[j]),all(x$covered==a$covered[j]),
    max(abs(x$gain_lo-a$gain_lo[j]))<1e-8,max(abs(x$change_hi-a$change_hi[j]))<1e-8)

  # Compare individual cells and pooled ratios against the independent RCC report.
  compare <- function(x,b,by_k=TRUE) {
    if(!by_k) { b$k <- "pooled"; b$pve <- "pooled" }
    else b$pve <- round(b$pve*100)
    tag <- function(d) paste(d$effect,d$k,d$pve,d$method,round(100*d$cut))
    b$effect <- b$scenario
    for (metric in c("power","coverage")) {
      y <- b[b$metric==metric,]
      j <- match(tag(x),tag(y))
      num <- if(metric=="power") x$recovered else x$covered
      den <- if(metric=="power") x$causal else x$sets
      stopifnot(length(j)==nrow(y),!anyNA(j),!anyDuplicated(j),
                all(num==y$numerator[j]),all(den==y$denominator[j]))
      if(metric=="power" && "lo95_pp" %in% names(y))
        stopifnot(max(abs(x$gain_lo-y$lo95_pp[j]))<1e-8)
    }
  }
  for(by_k in c(TRUE,FALSE)) {
    name <- if(by_k) "mix_dosage_by_k_pve.csv" else "mix_dosage_pooled.csv"
    b <- subset(read.csv(file.path(bk_dir,name)),rule!="all")
    b$cut <- as.numeric(sub("gt","",b$rule))/100
    b$method[b$method=="slider"] <- "npmle"
    b$method[b$method=="mix"] <- "mix_snp"
    b$method[b$method=="mix_coding_first"] <- "mix_coding_first_dosage"
    compare(subset(z,study=="paired" & rule=="dosage" & view=="magnitude" &
       (k!="pooled")==by_k & (pve!="pooled")==by_k),b,by_k)
  }
  for(m in c("npmle","uniform")) {
    b <- read.csv(file.path(bk_dir,m,"by_causal_count_and_pve.csv"))
    b$method[b$method=="slider"] <- m
    b$method[b$method=="mix"] <- "mix_snp"
    b$cut <- b$purity_gt
    compare(subset(z,study=="paired" & rule=="native" & k!="pooled" & pve!="pooled" &
                     view=="magnitude" & method %in% c("additive",m,"mix_snp")),b)
  }
  message("Verified all K=1 rows, pooling across K, signs and PVE, and RCC cell and pooled controls.")
  invisible(TRUE)
}

if(sys.nframe()==0L) {
  id <- commandArgs(TRUE)
  stopifnot(length(id)==1L,grepl("^[a-zA-Z0-9_-]+$",id))
  out <- file.path("summary/simulation",id)
  for(name in c("inputs.csv","outputs.csv")) {
    f <- read.csv(file.path(out,name))
    stopifnot(all(file.exists(f$file)),all(tools::md5sum(f$file)==f$md5))
  }
  bk_verify(read.csv(file.path(out,"estimates.csv")))
}
