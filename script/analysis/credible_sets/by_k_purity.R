# Ratios of pooled counts, paired within an experiment and over cutoffs.
source("script/analysis/credible_sets/by_k_archive.R")
bk_dir <- "output/slider_small_delta/paired_snp_full/summary"
bk_reference <- "plot/sim_plot/summary_cache/metric_summary.csv"
bk_k1 <- "summary/simulation/k1_purity_65717571_v1/estimates.csv"

bk_historical <- function(out) {
  a <- bk_files()
  paths <- file.path(out,"archive",sprintf("cell_%03d.rds",seq_len(nrow(a))))
  cells <- lapply(paths,readRDS)
  inputs <- vapply(cells,function(x) x$key$input,"")
  stopifnot(identical(inputs,a$file))
  v <- tools::md5sum(c(bk_file,bk_audit,"script/simulatio_script_plot/simulation_design.R"))
  stopifnot(all(vapply(cells,function(x) identical(v,x$key$version),TRUE)))
  magnitudes <- vapply(seq_len(nrow(a)),function(i) {
    val <- unique(abs(sim_effect_delta[as.numeric(a[i,sim_count_columns])>0]))
    if(length(val)>1) "mixed" else sprintf("%.2f",val)
  },"")
  signs <- ifelse(a$L_add>0,"zero",ifelse(a$L_rec+a$L_prec==0,"positive",
                         ifelse(a$L_dom+a$L_pdom==0,"negative","both")))
  j <- rep(seq_len(nrow(a)),a$included)
  meta <- data.frame(block=unlist(lapply(cells,"[[","seed"),use.names=FALSE),
     k=a$K[j],pve=round(100*a$pve[j]),effect=magnitudes[j],signs=signs[j],
     scenario=a$scenario[j],cell=j)
  arms <- lapply(names(bk_methods),function(m)
    do.call(rbind,lapply(cells,function(x)x$scores[[m]])))
  names(arms) <- names(bk_methods)
  # Verify every published allocation group, including mixed architectures.
  b <- subset(read.csv(bk_reference),method %in% bk_methods)
  stopifnot(nrow(meta)==239440L, !anyDuplicated(meta[c("block","cell")]))
  for (m in names(arms)) {
    x <- arms[[m]]
    totals <- rowsum(cbind(recovered=x[,"r50"],covered_cs=x[,"h50"],n_cs=x[,"n50"],
                     n_causal=meta$k,n_replicates=1),paste(meta$scenario,meta$pve,meta$k))
    expected <- b[b$method==bk_methods[m],]
    idx <- paste(expected$scenario,round(100*expected$pve),expected$K)
    stopifnot(!anyDuplicated(idx),setequal(idx,rownames(totals)),
              all(totals[idx,]==as.matrix(expected[colnames(totals)])))
  }
  message("Verified ",nrow(b)," original method-by-configuration group results.")
  list(meta=meta,arms=arms,raw=data.frame(file=inputs,md5=vapply(cells,function(x)x$key$md5,"")))
}

bk_paired <- function() {
  r <- readRDS(file.path(bk_dir,"replicates.rds"))
  m <- readRDS(file.path(bk_dir,"mix_comparison.rds"))
  ref <- subset(r$performance,method=="additive")
  id <- function(x) (x$rep_id-1L)*140L+x$cell
  ids <- id(ref)
  stopifnot(nrow(ref)==56000,!anyDuplicated(ids),all(ref$n_truth==ref$k),
            all(ref$block==ceiling(ref$rep_id/2)))
  ef <- subset(r$effects,method=="additive")
  j <- match(id(ef),ids)
  stopifnot(!anyNA(j),!anyDuplicated(ef[c("rep_id","cell","causal")]),
            all(tabulate(j,nbins=length(ids))==ref$k),
            all(abs(ef$delta[ef$scenario!="mixed"])==as.numeric(ef$scenario[ef$scenario!="mixed"])))
  npos <- tabulate(j[ef$delta>0],nbins=length(ids))
  signs <- ifelse(ref$scenario=="0.00","zero",ifelse(npos==0,"negative",
                     ifelse(npos==ref$k,"positive","both")))
  meta <- data.frame(block=ref$block,k=ref$k,pve=round(ref$pve*100),
                     effect=ref$scenario,signs=signs,cell=ref$cell)
  pack <- function(p,dosage) {
    p$method[p$method=="mix"] <- "mix_snp"
    p$method[p$method=="slider"] <- "npmle"
    p$method[p$method=="mix_coding_first"] <- "mix_coding_first_dosage"
    suffix <- if(dosage) paste0("_gt",bk_cuts) else c("",as.character(bk_cuts[-1]))
    nm <- unlist(lapply(c("n_cs","covered","recovered"),paste0,suffix))
    lapply(split(p,p$method),function(x) {
      a <- match(ids,id(x))
      stopifnot(nrow(x)==length(ids),!anyNA(a),!anyDuplicated(a),
                all(x$n_truth[a]==ref$k),all(x$k[a]==ref$k),all(x$block[a]==ref$block),
                all(x$pve[a]==ref$pve),all(x$scenario[a]==ref$scenario))
      y <- as.matrix(x[a,nm])
      colnames(y) <- paste0(rep(c("n","h","r"),each=length(bk_cuts)),bk_cuts)
      y
    })
  }
  old <- m$coding_first
  old$method <- "mix_old"
  list(meta=meta,native=pack(rbind(r$performance,old),FALSE),dosage=pack(m$dosage,TRUE))
}

# Group whole phenotypes, never label a mixed-sign phenotype by a single SNP.
# signed: all causal SNPs have identical signed delta, including zero.
# magnitude: any allocation of signs at the same absolute delta.
bk_groups <- function(meta) {
  out <- list()
  for(view in c("magnitude","signed","opposite","all")) {
    fx <- meta$effect
    if(view=="signed") {
      fx[meta$signs=="negative"] <- paste0("-",fx[meta$signs=="negative"])
      fx[meta$effect=="mixed"|meta$signs=="both"] <- NA_character_
    } else if(view=="opposite") {
      fx[meta$effect=="mixed"|meta$signs!="both"] <- NA_character_
    } else if(view=="all") fx[] <- "all"
    for(pool_k in c(TRUE,FALSE)) for(pool_p in c(TRUE,FALSE)) {
      keep <- !is.na(fx) & (!pool_p | meta$pve>=10)
      key <- paste(view,fx,if(pool_k)"pooled" else meta$k,
                   if(pool_p)"pooled" else meta$pve,sep="/")
      out <- c(out,split(which(keep),key[keep]))
    }
  }
  out
}

# Each column represents one cutoff. Cluster ratio influences over seeds or
# sign-balanced replicate pairs. Subtract influences before calculating SEs.
bk_ratio <- function(a,b) {
  if(ncol(b)==1L) b <- b[,rep(1L,ncol(a)),drop=FALSE]
  den <- colSums(b)
  val <- colSums(a)/den
  val[den==0] <- NA_real_
  infl <- sweep(a-sweep(b,2,val,"*"),2,den,"/")
  list(v=val,z=infl)
}
bk_diff <- function(x,y) list(v=x$v-y$v,z=x$z-y$z)
bk_ci <- function(x) {
  n <- nrow(x$z)
  h <- 1.96*sqrt(n/(n-1)*colSums(x$z^2))
  unname(100*cbind(x$v,x$v-h,x$v+h))
}

bk_summarize <- function(meta,arms,study,rule) {
  arms <- arms[c("additive",setdiff(names(arms),"additive"))]
  for(x in arms) {
    stopifnot(nrow(x)==nrow(meta),ncol(x)==21,all(x>=0),
              all(x[,8:14]<=x[,1:7]),all(x[,15:21]<=meta$k),
              all((x[,8:14]>0)==(x[,15:21]>0)),
              all(x[,c(2:7,9:14,16:21)]<=x[,c(1:6,8:13,15:20)]))
  }
  groups <- bk_groups(meta)
  pooled <- lapply(names(groups),function(label) {
    tag <- strsplit(label,"/",fixed=TRUE)[[1]]
    i <- groups[[label]]
    b <- meta$block[i]
    truth <- rowsum(matrix(meta$k[i],ncol=1L),b,reorder=FALSE)
    stopifnot(nrow(truth)>1L)
    est <- lapply(arms,function(x) {
      t <- rowsum(x[i,,drop=FALSE],b,reorder=FALSE)
      r <- t[,15:21]
      list(power=bk_ratio(r,truth),coverage=bk_ratio(t[,8:14],t[,1:7]),
        retained=bk_ratio(r,r[,1,drop=FALSE]),no_cs=colSums(x[i,1:7]==0),
        counts=colSums(t))
    })
    ref <- est$additive
    parts <- lapply(names(est),function(m) {
      y <- est[[m]]
      power <- bk_ci(y$power)
      coverage <- bk_ci(y$coverage)
      diff <- bk_diff(y$power,ref$power)
      gain <- bk_ci(diff)
      change <- bk_ci(list(v=diff$v-diff$v[1],z=diff$z-diff$z[,1]))
      cg <- bk_ci(bk_diff(y$coverage,ref$coverage))
      ret <- bk_ci(y$retained)
      rg <- bk_ci(bk_diff(y$retained,ref$retained))
      cbind(sets=y$counts[1:7],covered=y$counts[8:14],recovered=y$counts[15:21],
         no_cs=y$no_cs,base_recovered=y$counts[15],
         power=power[,1],power_lo=power[,2],power_hi=power[,3],
         coverage=coverage[,1],coverage_lo=coverage[,2],coverage_hi=coverage[,3],
         power_gain=gain[,1],gain_lo=gain[,2],gain_hi=gain[,3],
         coverage_gain=cg[,1],cov_gain_lo=cg[,2],cov_gain_hi=cg[,3],
         gain_change=change[,1],change_lo=change[,2],change_hi=change[,3],
         retained=ret[,1],retained_lo=ret[,2],retained_hi=ret[,3],
         retention_gain=rg[,1],retention_gain_lo=rg[,2],retention_gain_hi=rg[,3])
    })
    data.frame(study=study,rule=rule,view=tag[1],effect=tag[2],k=tag[3],pve=tag[4],
       method=rep(names(est),each=length(bk_cuts)),cut=bk_cuts/100,replicates=length(i),
       causal=sum(truth),blocks=nrow(truth),do.call(rbind,parts),row.names=NULL)
  })
  do.call(rbind,pooled)
}
