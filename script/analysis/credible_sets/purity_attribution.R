#!/usr/bin/env Rscript
# Run from the project root. Read only the saved paired summaries.
# Report 65717571. Historical purity > 0.50 and CS delta lfsr < 0.05.
source("script/simulation_slider_small_delta/summaries.R")
root <- "output/slider_small_delta/paired_snp_full/summary"
inputs <- c(file.path(root,c("replicates.rds","archived_uniform_checks.csv")),
  "summary/simulation/native_purity/by_scenario.csv",
  "summary/simulation/historical_purity_65717571_v1/estimates.csv",
  "slider_fit_npmle_unimod/summaries/npmle/vs_susie1.0/agreement_high_purity_counts_by_gene_tissue.csv",
  "output/figure_manuscript/agreement/agreement_cs_details.csv",
  "summary/simulation/paired_snp_65717571_v1/cs_ledger.csv",
  "script/simulation_slider_small_delta/summaries.R",
  "script/analysis/credible_sets/purity_attribution.R")

# Reconcile the previous 49,600-phenotype plot with the extended study.
historical <- function() {
  replay <- read.csv(inputs[2])
  stopifnot(nrow(replay)==3, all(replay$paired_datasets==49600), all(replay[3:6]==0))
  old <- read.csv(inputs[3])
  new <- read.csv(inputs[4])
  x <- subset(old,method=="slider")
  y <- subset(new,method=="uniform" & k=="all" & pve=="all")
  y <- y[match(paste(x$scenario,round(100*x$purity_gt)),paste(y$scenario,y$cut)),]
  stopifnot(nrow(x)==56,all(x$n_truth==y$causal),all(x$recovered==y$recovered),
            all(x$n_cs==y$sets),all(x$covered==y$covered),
            all(abs(x$gain_pp-y$gain)<1e-8),all(y$scenario!="0.00"))
  x$net <- y$recovered_diff
  do.call(rbind,lapply(split(x,x$purity_gt),function(d) {
    large <- d$scenario %in% c("0.75","1.00")
    small <- d$scenario %in% c("0.05","0.10","0.20")
    stopifnot(sum(d$n_truth)==126400,sum(d$datasets)==49600)
    data.frame(cut=d$purity_gt[1],causal=sum(d$n_truth),net=sum(d$net),
      gain_pp=100*sum(d$net)/sum(d$n_truth),large_n=sum(d$n_truth[large]),
      large_net=sum(d$net[large]),large_pct_of_net=100*sum(d$net[large])/sum(d$net),
      without_large_gain_pp=100*sum(d$net[!large])/sum(d$n_truth[!large]),
      small_gain_pp=100*sum(d$net[small])/sum(d$n_truth[small]))
  }))
}

# Classify gene-tissue pairs before looking at Slider. Include losses.
partition_cs <- function(label, a, b, reported, overlap, calls, recovered=rep(NA_real_,length(a))) {
  stopifnot(all(a<=reported),all(overlap<=b),all(calls<=b),all(overlap[reported==0]==0))
  strata <- ifelse(a>0,"at_least_one_high",ifelse(reported>0,"only_low","none"))
  do.call(rbind,lapply(split(seq_along(a),strata),function(i) {
    j <- i[calls[i]==0]
    net <- b[i]-a[i]
    data.frame(study=label,baseline=strata[i[1]],pairs=length(i),
      additive=sum(a[i]),slider=sum(b[i]),gross_gain=sum(pmax(net,0)),
      gross_loss=sum(pmax(-net,0)),net=sum(net),net_per_100_baseline_cs=100*sum(net)/sum(a),
      net_without_call=sum(b[j]-a[j]),net_recoveries=sum(recovered[i]),
      net_recoveries_without_call=sum(recovered[j]),low_only_overlap=sum(overlap[i]),
      low_only_overlap_without_call=sum(overlap[j]))
  }))
}

# Within replicate, K and PVE, the additive control uses the same SNPs,
# effect signs and noise. Conditioning on no calls is an exploratory comparison.
paired_delta <- function(a,s,prior) {
  key <- function(x) paste(x$rep_id,x$k,x$pve)
  zero <- which(a$scenario=="0.00")
  j <- zero[match(key(a),key(a)[zero])]
  stopifnot(length(zero)==6400,!anyDuplicated(key(a)[zero]),!anyNA(j),
    all(s$block==ceiling(a$rep_id/2)),all(a$k==s$n_truth),
    all(s$prior_tissue==s$prior_tissue[j]),all(a$rep_id==s$rep_id),all(a$cell==s$cell))
  none <- with(s,low_called05+high_called05+disjoint_called05==0)
  # Include fits returning zero retained CSs. Otherwise losses are censored.
  masks <- list(all=rep(TRUE,nrow(s)),neither_called=none & none[j])
  counts <- list(all=rep(TRUE,nrow(s)),single=s$k==1,multiple=s$k>1)
  out <- list()
  for(scope in names(masks)) for(k in names(counts)) {
    eligible <- which(masks[[scope]] & counts[[k]])
    for(i in split(eligible,a$scenario[eligible])) {
      z <- j[i]
      stopifnot(!anyDuplicated(z))
      n <- sum(a$k[i])
      # Retain all 200 blocks for uncertainty, including empty strata.
      interval <- function(values,prefix) {
        v <- numeric(nrow(a))
        v[i] <- values
        den <- numeric(nrow(a))
        den[i] <- a$k[i]
        ci <- 100*sd_interval(sd_ratio(v,den,a$block))[c(1,3,4)]
        as.data.frame(as.list(setNames(ci,paste0(prefix,c("_pp","_lo","_hi")))))
      }
      contrast <- function(rule) {
        y <- s[[paste0(rule,"_recovered")]]-a[[paste0(rule,"_recovered")]]
        cbind(interval(y[i],rule),interval(y[i]-y[z],paste0(rule,"_vs_zero")))
      }
      out[[length(out)+1L]] <- data.frame(prior,scope,k,scenario=a$scenario[i[1]],
        phenotypes=length(i),causal=n,additive=sum(a$native_recovered[i]),
        slider=sum(s$native_recovered[i]),additive_at_zero=sum(a$native_recovered[z]),
        slider_at_zero=sum(s$native_recovered[z]),
        contrast("native"),contrast("raw"),contrast("all"))
    }
  }
  do.call(rbind,out)
}

build <- function(id) {
  stopifnot(length(id)==1L,grepl("^purity_attribution_[a-zA-Z0-9_-]+$",id))
  dest <- file.path("summary/simulation",id)
  stopifnot(!file.exists(dest),all(file.exists(inputs)))
  old <- historical()
  g <- read.csv(inputs[5])
  y <- subset(read.csv(inputs[6]),method=="npmle")
  key <- function(x) paste(x$gene,x$tissue,sep="\r")
  j <- match(key(y),key(g))
  stopifnot(!anyNA(j),!anyDuplicated(key(g)),all(g$purity_threshold==.5),
    all(g$purity_rule==">"),all(y$purity>.5),!anyNA(y$lt05),
    all(tabulate(j,nrow(g))==g$n_cs_slider))
  gt <- partition_cs("GTEx",g$n_cs_additive,g$n_cs_slider,g$reported_n_cs_additive,
     tabulate(j[y$low & !y$hp],nrow(g)),tabulate(j[y$lt05],nrow(g)))
  r <- readRDS(inputs[1])
  p <- split(r$purity,r$purity$method)
  a <- p$additive
  s <- p$slider
  stopifnot(nrow(a)==56000,all(table(a$rep_id,a$cell)==1))
  truth <- subset(r$effects,method=="additive")
  base <- subset(truth,scenario=="0.00")
  id_snp <- function(x) paste(x$rep_id,x$k,x$pve,x$causal)
  b <- base[match(id_snp(truth),id_snp(base)),]
  stopifnot(!anyDuplicated(id_snp(base)),nrow(truth)==142400,nrow(base)==16000,
    all(truth$maf==b$maf),all(truth$beta_sign==b$beta_sign),all(b$delta==0),
    all((truth$delta==0)==(truth$scenario=="0.00")))
  sim <- function(i,label) partition_cs(label,a$native_n_cs[i],s$native_n_cs[i],
    a$all_n_cs[i],s$overlap_low_only[i],(s$high_called05+s$low_called05+s$disjoint_called05)[i],
    s$native_recovered[i]-a$native_recovered[i])
  cs <- rbind(gt,sim(which(a$scenario=="0.00"),"additive"),sim(seq_len(nrow(a)),"full"))
  ref <- read.csv(inputs[7])
  for(label in unique(cs$study)) {
    d <- cs[cs$study==label,]
    w <- ref[ref$source==if(label=="GTEx") "GTEx" else "Simulation",]
    w <- w[w$group==if(label=="additive") "0.00" else "all",]
    stopifnot(nrow(w)==1,sum(d$pairs)==w$regions,sum(d$net)==w$net,
      sum(d$net_without_call)==w$no_call_net,sum(d$gross_loss)==w$lost,
      d$low_only_overlap_without_call[d$baseline=="only_low"]==w$no_call_low_overlap_cs)
  }
  pairs <- rbind(paired_delta(a,s,"npmle"),paired_delta(a,p$uniform,"uniform"))
  pooled <- subset(pairs,scope=="all" & k=="all")
  stopifnot(nrow(pooled)==18,all(pooled$causal==ifelse(pooled$scenario=="mixed",14400,16000)),
    all(abs(pooled$native_pp-100*(pooled$slider-pooled$additive)/pooled$causal)<1e-9),
    all(pairs$native_vs_zero_pp[pairs$scenario=="0.00"]==0))
  stopifnot(dir.create(dest,recursive=TRUE))
  save <- function(x,nm) write.csv(x,file.path(dest,paste0(nm,".csv")),row.names=FALSE)
  save(old,"historical_pool")
  save(cs,"cs_counts")
  save(pairs,"paired_delta")
  save(data.frame(path=inputs,md5=unname(tools::md5sum(inputs))),"inputs")
  writeLines(capture.output(sessionInfo()),file.path(dest,"sessionInfo.txt"))
  message("Validated historical pool, CS counts and ",nrow(pairs)," paired rows in ",dest)
}
if(sys.nframe()==0L) build(commandArgs(TRUE))
