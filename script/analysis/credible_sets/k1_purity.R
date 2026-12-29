# Single-causal-SNP analysis. Use script/plot/simulation/k1_purity.R as the entry point.
source("script/analysis/credible_sets/k1_purity_archive.R")
source("script/simulation_slider_small_delta/summaries.R")
k1_cuts <- c(50,60,70,80,90,95,99)
k1_dir <- "output/slider_small_delta/paired_snp_full/summary"
k1_reference <- "plot/sim_plot/summary_cache/metric_summary.csv"

# Each method has one row per phenotype, including zero-set fits. One covered
# set suffices for recovery. Two covering sets still count twice for coverage.
k1_historical <- function(rows) {
  stopifnot(all(is.na(rows$purity) | rows$purity>.5))
  id <- paste(rows$seed,rows$pve,rows$delta,rows$method)
  i <- !duplicated(id)
  data <- rows[i,c("seed","delta","pve","method")]
  data$block <- data$seed
  for (t in k1_cuts) {
    keep <- is.finite(rows$purity) & rows$purity>t/100
    n <- rowsum(cbind(sets=keep*1,covered=keep*rows$hit),id,reorder=FALSE)
    stopifnot(identical(rownames(n),id[i]))
    data[[paste0("n",t)]] <- n[,1]
    data[[paste0("h",t)]] <- n[,2]
  }
  split(data,data$method)
}

# Use the generating sign, which is stored in effects rather than scenario.
# MIX coding-first uses the original LD screen. MIX SNP-first uses dosage LD.
k1_recent <- function(dir=k1_dir,dosage=FALSE) {
  r <- readRDS(file.path(dir,"replicates.rds"))
  m <- readRDS(file.path(dir,"mix_comparison.rds"))
  e <- subset(r$effects,k==1 & method=="additive")
  id <- function(x) paste(x$rep_id,x$cell)
  stopifnot(nrow(e)==12800,!anyDuplicated(id(e)),all(table(e$delta[e$delta!=0])==800),
            sum(e$delta==0)==1600,all(abs(e$delta)==as.numeric(e$scenario)))
  if (dosage) {
    p <- subset(m$dosage,k==1)
    p$method[p$method=="mix_coding_first"] <- "mix_coding_first_dosage"
  } else {
    old <- subset(m$coding_first,k==1)
    old$method <- "mix_old"
    p <- rbind(subset(r$performance,k==1),old)
  }
  p$method[p$method=="mix"] <- "mix_snp"
  p$method[p$method=="slider"] <- "npmle"
  lapply(split(p,p$method),function(x) {
    j <- match(id(x),id(e))
    stopifnot(length(j)==nrow(e),!anyDuplicated(j),!anyNA(j),
              all(e$pve[j]==x$pve),all(e$block[j]==x$block))
    d <- data.frame(seed=x$rep_id,delta=e$delta[j],pve=x$pve,method=x$method,block=x$block)
    for (t in k1_cuts) {
      suffix <- if (dosage) paste0("_gt",t) else if (t==50) "" else as.character(t)
      d[[paste0("n",t)]] <- x[[paste0("n_cs",suffix)]]
      hit <- x[[paste0("covered",suffix)]]
      stopifnot(length(hit)==nrow(e),all((hit>0)==x[[paste0("recovered",suffix)]]))
      d[[paste0("h",t)]] <- hit
    }
    d
  })
}

# Ratios of pooled counts. Pair by seed in the original experiment and by
# the original sign-balanced two-replicate block in the new one.
k1_summarize <- function(arms,study,rule) {
  a <- arms$additive
  make_id <- function(x) paste(x$seed,x$pve,x$delta)
  id <- make_id(a)
  stopifnot(!anyDuplicated(id))
  arms <- lapply(arms,function(x) {
    j <- match(id,make_id(x))
    stopifnot(nrow(x)==length(j),!anyNA(j),!anyDuplicated(j),all(x$block[j]==a$block))
    x <- x[j,]
    last <- list(n=Inf,h=Inf)
    for(t in k1_cuts) {
      n <- x[[paste0("n",t)]]
      h <- x[[paste0("h",t)]]
      stopifnot(all(h>=0 & h<=n & n<=last$n & h<=last$h))
      last <- list(n=n,h=h)
    }
    x
  })
  output <- list()
  for (view in c("signed","magnitude")) {
    delta <- if (view=="signed") a$delta else abs(a$delta)
    for (pve in c(0,sort(unique(a$pve)))) {
      # Pool the four manuscript PVE levels only. The archived 5% stays separate.
      rows <- if(pve==0) which(a$pve>=.10) else which(a$pve==pve)
      for(i in split(rows,delta[rows])) {
        one <- rep(1,length(i))
        ratio <- function(y,n=one) sd_ratio(as.numeric(y),n,a$block[i])
        ci <- function(x,y=NULL) unname(100*sd_interval(x,y))
        score <- function(x,t) {
          h <- x[[paste0("h",t)]][i]
          n <- x[[paste0("n",t)]][i]
          list(power=ratio(h>0),coverage=ratio(h,n),hit=h>0,none=sum(n==0))
        }
        for (t in k1_cuts) {
          ref <- score(a,t)
          for (name in names(arms)) {
            x <- arms[[name]]
            y <- score(x,t)
            p <- ci(y$power)
            cvr <- ci(y$coverage)
            dp <- ci(y$power,ref$power)
            dc <- ci(y$coverage,ref$coverage)
            before <- (x$h50[i]>0)-(a$h50[i]>0)
            change <- ci(ratio(y$hit-ref$hit-before))
            gain <- y$hit & !ref$hit
            loss <- ref$hit & !y$hit
            output[[length(output)+1L]] <- list(study=study,rule=rule,view=view,delta=delta[i[1]],
              pve=if(pve==0) "pooled" else sprintf("%d",round(100*pve)),
              method=name,cut=t/100,replicates=length(i),blocks=y$power$blocks,
              recovered=y$power$a,sets=y$coverage$b,covered=y$coverage$a,no_cs=y$none,
              power=p[1],power_lo=p[3],power_hi=p[4],
              coverage=cvr[1],coverage_lo=cvr[3],coverage_hi=cvr[4],
              power_gain=dp[1],gain_lo=dp[3],gain_hi=dp[4],
              coverage_gain=dc[1],cov_gain_lo=dc[3],cov_gain_hi=dc[4],
              gain_change=change[1],change_lo=change[3],change_hi=change[4],
              gained=sum(gain),lost=sum(loss),
              gained_already_additive_at_50=sum(gain & a$h50[i]>0),
              lost_already_method_at_50=sum(loss & x$h50[i]>0))
          }
        }
      }
    }
  }
  as.data.frame(lapply(names(output[[1]]),function(n)
    vapply(output,"[[",if(is.character(output[[1]][[n]])) "" else 0,n)) |>
      setNames(names(output[[1]])),stringsAsFactors=FALSE)
}

k1_verify <- function(z,dir=k1_dir) {
  stopifnot(!anyDuplicated(z[c("study","rule","view","delta","pve","method","cut")]),
            all(z$recovered<=z$replicates-z$no_cs),all(z$covered<=z$sets),
            all(z$recovered<=z$covered),all(z$sets>0),
            max(abs(z$power_gain-100*(z$gained-z$lost)/z$replicates))<1e-9)
  # Recreate the publication results (including 5% PVE in the source cache).
  b <- subset(read.csv(k1_reference),K==1 & method %in% k1_old_methods)
  x <- subset(z,study=="original" & view=="signed" & pve!="pooled" & cut==.5)
  scenario <- paste(sim_effect_labels[match(x$delta,sim_effect_delta)],"only")
  j <- match(paste(scenario,x$pve,k1_old_methods[x$method]),paste(b$scenario,round(100*b$pve),b$method))
  stopifnot(nrow(x)==75,nrow(b)==75,!anyNA(j),!anyDuplicated(j),
            all(x$replicates==b$n_causal[j]),all(x$sets==b$n_cs[j]),
            all(x$recovered==b$recovered[j]),all(x$covered==b$covered_cs[j]))
  # RCC tables at fixed magnitude pool signs. Check every K=1 condition.
  b <- subset(read.csv(file.path(dir,"mix_dosage_by_k_pve.csv")),k==1 & metric=="power" & rule!="all")
  x <- subset(z,study=="paired" & rule=="dosage" & view=="magnitude" & pve!="pooled")
  b$method[b$method=="slider"] <- "npmle"
  b$method[b$method=="mix"] <- "mix_snp"
  b$method[b$method=="mix_coding_first"] <- "mix_coding_first_dosage"
  j <- match(paste(x$delta,x$pve,x$method,round(100*x$cut)),
             paste(as.numeric(b$scenario),round(b$pve*100),b$method,sub("^gt","",b$rule)))
  stopifnot(length(j)==nrow(b),!anyNA(j),!anyDuplicated(j),all(x$sets==b$cs[j]),
            all(x$recovered==b$numerator[j]),all(x$replicates==b$denominator[j]),
            max(abs(x$gain_lo-b$lo95_pp[j]))<1e-8)
  for (m in c("npmle","uniform")) {
    b <- subset(read.csv(file.path(dir,m,"by_causal_count_and_pve.csv")),k==1 & metric=="coverage")
    x <- subset(z,study=="paired" & rule=="native" & view=="magnitude" &
                    pve!="pooled" & method %in% c("additive",m,"mix_snp"))
    b$method[b$method=="slider"] <- m
    b$method[b$method=="mix"] <- "mix_snp"
    j <- match(paste(x$delta,x$pve,x$method,x$cut),
               paste(as.numeric(b$scenario),round(b$pve*100),b$method,b$purity_gt))
    stopifnot(length(j)==nrow(b),!anyNA(j),!anyDuplicated(j),
              all(x$sets==b$denominator[j]),all(x$covered==b$numerator[j]))
  }
  message("Verified 75 original K=1 results and all new K=1 dosage and native controls.")
  invisible(TRUE)
}

k1_analysis <- function(cache) {
  rows <- k1_extract_archive(cache)
  z <- rbind(k1_summarize(k1_historical(rows),"original","native"),
             k1_summarize(k1_recent(),"paired","native"),
             k1_summarize(k1_recent(dosage=TRUE),"paired","dosage"))
  k1_verify(z)
  z
}
