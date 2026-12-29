# Summary-only analysis of the paired 400 x 140 run. Run the plot driver
# from the project root. No genotype access or model fitting is required.
engine <- "script/simulation_slider_small_delta"
for (f in c("metrics.R","summaries.R","paired/report.R"))
  source(file.path(engine,f),local=TRUE)

pct <- function(n,d) ifelse(d>0,100*n/d,NA_real_)
key <- function(x) paste(x$gene,x$tissue,sep="\r")
by_group <- function(x,group,fun) sd_bind(lapply(split(x,group),fun))

# Keep the denominator for the decomposition fixed at all retained additive CSs.
# All sets in a region contribute to the same call category, including losses.
cs_ledger <- function(source, group, a, b, reported, calls, low, covered=NULL, blocks=NULL) {
  stopifnot(!anyNA(c(a,b,reported,calls,low)), all(a<=reported & low<=b & calls<=b),
            all(low[reported==0]==0))
  zero <- a==0
  weak <- zero & reported>0
  none <- calls==0
  z <- b-a
  index <- weak & none
  n <- sum(a)
  hit <- sum(low[index])
  cov <- rep(NA_real_,3)
  if (!is.null(covered)) {
    stopifnot(all(covered<=low))
    ci <- sd_interval(sd_ratio(covered*index,low*index,blocks))
    cov <- 100*ci[c(1,3,4)]
  }
  data.frame(source,group,regions=length(a),baseline=n,slider=sum(b),
    gained=sum(pmax(0,z)),lost=sum(pmax(0,-z)),net=sum(z),net_pct=pct(sum(z),n),
    calls=sum(calls),call_pct=pct(sum(calls),sum(b)),no_call_net=sum(z[none]),
    no_call_net_pct=pct(sum(z[none]),n),called_net_pct=pct(sum(z[!none]),n),
    no_call_gain=sum(pmax(0,z[none])),no_call_loss=sum(pmax(0,-z[none])),
    baseline_zero=sum(zero),baseline_zero_gain=sum(b[zero]),
    no_call_zero_gain=sum(b[zero & none]),no_call_positive_net=sum(z[!zero & none]),
    low_only_regions=sum(weak),low_only_per_100_baseline=pct(sum(weak),n),
    low_overlap_cs=sum(low[weak]),no_call_low_overlap_regions=sum(low[index]>0),
    no_call_low_overlap_cs=hit,overlap_per_100_low_only=pct(hit,sum(weak)),
    overlap_per_100_baseline=pct(hit,n),
    covered=if(is.null(covered)) NA else sum(covered[index]),
    coverage_pct=cov[1],coverage_lo=cov[2],coverage_hi=cov[3],row.names=NULL)
}

# Validate GTEx calls against the independent list of significant CSs,
# restricting to paired gene-tissue regions. Only the 0.05 rule is used here.
gtex_ledger <- function(path,details) {
  g <- read.csv(file.path(path,"agreement_high_purity_counts_by_gene_tissue.csv"))
  s <- subset(read.csv(details),method=="npmle")
  positive <- read.csv(file.path(path,"plot/slider_cs_lfsr_lt_0.05/selected_cs.csv"))
  id <- key(g)
  i <- match(key(s),id)
  count <- function(flag) tabulate(i[flag],nrow(g))
  positive <- positive[key(positive) %in% id,]
  stopifnot(nrow(g)==398256, !anyDuplicated(id), !anyNA(i),
    all(g$purity_rule==">" & g$purity_threshold==.5), all(s$purity>.5),
    all(g$n_missing_purity_additive==0),all(g$n_cs_slider==tabulate(i,nrow(g))),
    all(g$reported_n_cs_additive==g$n_cs_additive+g$n_at_or_below_threshold_additive),
    !anyNA(s$lt05),!anyDuplicated(paste(key(s),s$cs)),all(positive$cs_lfsr<.05),
    setequal(paste(key(positive),positive$cs),paste(key(s)[s$lt05],s$cs[s$lt05])),
    all(s$new==(g$n_cs_additive[i]==0)), all(!s$hp[s$new]))
  cs_ledger("GTEx","all",g$n_cs_additive,g$n_cs_slider,g$reported_n_cs_additive,
            count(s$lt05),count(s$low & !s$hp))
}

# The native rule reproduces the RCC plots. The dosage rule uses a common
# LD matrix for all four methods and adds coding-first MIX as a sensitivity.
paired_rates <- function(arms,rule) {
  a <- arms$additive
  groups <- c(split(seq_len(nrow(a)),a$scenario),
              split(seq_len(nrow(a)),interaction(a$scenario,a$k,drop=TRUE)))
  sd_bind(lapply(groups,function(i) {
    rate <- function(x) list(power=sd_ratio(x$recovered[i],x$k[i],x$block[i]),
                             coverage=sd_ratio(x$covered[i],x$n_cs[i],x$block[i]))
    r <- lapply(arms,rate)
    sd_bind(lapply(names(r),function(m) sd_bind(lapply(names(r[[m]]),function(metric) {
      v <- r[[m]][[metric]]
      ci <- 100*sd_interval(v,r$additive[[metric]])
      data.frame(rule,scenario=a$scenario[i[1]],k=if(length(unique(a$k[i]))==1) a$k[i[1]] else "all",
                 method=m,metric,phenotypes=length(i),num=v$a,den=v$b,pct=100*v$value,
                 gain_pp=ci[1],lo_pp=ci[3],hi_pp=ci[4],row.names=NULL)
    }))))
  }))
}

# Split the paired power difference using the *same* set of SNP occurrences
# on both sides. These post-fit strata describe where the net change occurs.
paired_recovery <- function(e,purity) {
  s <- e$slider
  gain <- s$recovered & !e$additive$recovered
  loss <- !s$recovered & e$additive$recovered
  own <- s$recovered & s$cs_lfsr<.05
  none <- with(purity,low_called05+high_called05+disjoint_called05==0)
  none <- rep(none,purity$k)
  stopifnot(all(rep(purity$rep_id,purity$k)==s$rep_id),
            all(rep(purity$cell,purity$k)==s$cell),!any(own & none))
  sd_bind(lapply(split(seq_len(nrow(s)),s$scenario),function(i) {
    interval <- function(x) 100*sd_interval(sd_ratio(x[i],rep(1,length(i)),s$block[i]))
    u <- interval((gain-loss)*none)
    all <- interval(gain-loss)
    data.frame(scenario=s$scenario[i[1]],n=length(i),gained=sum(gain[i]),lost=sum(loss[i]),
      net=sum(gain[i]-loss[i]),net_pp=all[1],lo_pp=all[3],hi_pp=all[4],
      gain_without_containing_cs_call=sum(gain[i] & !own[i]),
      gain_in_no_call_fit=sum(gain[i] & none[i]),loss_in_no_call_fit=sum(loss[i] & none[i]),
      no_call_contribution_pp=u[1],no_call_lo_pp=u[3],no_call_hi_pp=u[4],
      called_contribution_pp=all[1]-u[1],row.names=NULL)
  }))
}

# K=1 makes duplicate coverage identifiable with no component matching.
# Require distinct SNP sets, even if they have the same lead variant.
repeat_coverage <- function(m) {
  d <- subset(m$dosage,k==1)
  stopifnot(all(d$recovered_gt50==(d$covered_gt50>0)))
  tab <- function(x) data.frame(method=x$method[1],scenario=x$scenario[1],
    pve=if(length(unique(x$pve))==1) sprintf("%.1f",x$pve[1]) else "all",
    datasets=nrow(x),sets=sum(x$n_cs_gt50),covered=sum(x$covered_gt50),
    recovered=sum(x$recovered_gt50),multiple=sum(x$covered_gt50>1),
    multiple_pct=100*mean(x$covered_gt50>1),power_pct=100*mean(x$recovered_gt50),
    coverage_pct=pct(sum(x$covered_gt50),sum(x$n_cs_gt50)))
  b <- subset(m$cs,k==1 & retained & covered)
  id <- function(x) paste(x$rep_id,x$cell)
  mix <- subset(d,method=="mix")
  j <- match(id(b),id(mix))
  stopifnot(!anyNA(j),!anyDuplicated(paste(j,b$component)),
            all(tabulate(j,nrow(mix))==mix$covered_gt50))
  mass <- as.matrix(b[c("additive_share","dominant_share","recessive_share")])
  stopifnot(max(abs(rowSums(mass)-1))<1e-8)
  b$largest <- sub("_share","",colnames(mass)[max.col(mass,ties.method="first")])
  b$pair <- j
  b <- b[mix$covered_gt50[j]>1,]
  pairs <- by_group(b,b$pair,function(x)
    data.frame(scenario=x$scenario[1],pve=x$pve[1],sets=nrow(x),
               one_lead=length(unique(x$lead))==1,
               coding=paste(sort(x$largest),collapse=" + ")))
  list(k1=rbind(by_group(d,interaction(d$scenario,d$method,drop=TRUE),tab),
                by_group(d,interaction(d$scenario,d$method,d$pve,drop=TRUE),tab)),
       mix_codings=aggregate(list(datasets=rep(1,nrow(pairs))),pairs,sum))
}

paired_review <- function(run="output/slider_small_delta/paired_snp_full",
                          gtex="slider_fit_npmle_unimod/summaries/npmle/vs_susie1.0",
                          details="output/figure_manuscript/agreement/agreement_cs_details.csv") {
  path <- file.path(run,"summary")
  read <- function(f) read.csv(file.path(path,f))
  plan <- readRDS(file.path(run,"plan.rds"))
  qc <- read("loci_qc.csv")
  time <- read("timing.csv")
  old <- read("archived_uniform_checks.csv")
  src <- c("metrics.R","summaries.R","paired/report.R","paired/purity.R","paired/mix_compare.R")
  stopifnot(all(unname(tools::md5sum(file.path(engine,src)))==plan$hashes[basename(src)]),
    isTRUE(plan$settings$mix_snp_first),all(qc$n==500),nrow(qc)==400,
    nrow(time)==56000,all(time$status=="ok"),all(table(time$rep_id,time$cell)==1),
    nrow(old)==3,all(old$paired_datasets==49600),all(old[3:6]==0))
  r <- readRDS(file.path(path,"replicates.rds"))
  m <- readRDS(file.path(path,"mix_comparison.rds"))
  p <- sd_paired_align(r$performance)
  e <- sd_paired_align(r$effects,TRUE)
  a <- p$additive
  stopifnot(nrow(a)==56000,sum(a$k)==142400,all(a$k==a$n_truth),
    all(a$k==plan$design$k[a$cell]),all(a$scenario==plan$design$scenario[a$cell]),
    all(a$pve==plan$design$pve[a$cell]),all(a$prior_tissue==qc$prior_tissue[a$rep_id]),
    all(a$prior_tissue %in% rownames(plan$priors)),nrow(plan$priors)==21,
    all(table(a$rep_id,a$cell)==1),all(table(a$scenario)[names(table(a$scenario))!="mixed"]==6400))
  ids <- c("rep_id","cell","block","k","pve","scenario","prior_tissue")
  align <- function(x) {
    x <- x[order(x$rep_id,x$cell),]
    stopifnot(nrow(x)==nrow(a),identical(lapply(x[ids],unname),lapply(a[ids],unname)))
    x
  }
  dose <- lapply(split(m$dosage,m$dosage$method),function(x) {
    x <- align(x)
    transform(x,n_cs=n_cs_gt50,covered=covered_gt50,recovered=recovered_gt50)
  })
  native <- lapply(split(r$purity,r$purity$method),align)
  j <- rep(seq_len(nrow(a)),a$k)
  for (nm in names(p)) {
    x <- e[[nm]]
    stopifnot(all(x$rep_id==a$rep_id[j]),all(x$cell==a$cell[j]),all(x$causal==sequence(a$k)),
              all(p[[nm]]$recovered==rowsum(as.integer(x$recovered),j)[,1]))
    for (field in c("n_cs","covered","recovered")) {
      if(nm %in% names(native)) stopifnot(
        all(native[[nm]][[paste0("native_",field)]]==p[[nm]][[field]]),
        all(native[[nm]][[paste0("raw_",field)]]==dose[[nm]][[field]]))
      if(nm %in% c("mix","additive")) stopifnot(all(p[[nm]][[field]]==dose[[nm]][[field]]))
    }
  }
  rates <- rbind(paired_rates(p,"native"),paired_rates(dose,"dosage"))
  s <- native$slider
  base <- native$additive
  group <- function(i,label) cs_ledger("Simulation",label,base$native_n_cs[i],
    s$native_n_cs[i],base$all_n_cs[i],s$low_called05[i]+s$disjoint_called05[i]+s$high_called05[i],
    s$overlap_low_only[i],s$low_covered[i],s$block[i])
  ledger <- function(v) sd_bind(lapply(sort(unique(v)),function(w) group(which(v==w),as.character(w))))
  total <- rbind(gtex_ledger(gtex,details),group(seq_len(nrow(s)),"all"),ledger(s$scenario))
  rec <- paired_recovery(e,s)
  # Reconcile independent sources and ensure none of the nets double-counts gains.
  raw <- read("purity_accounting.csv")
  raw <- subset(raw,method=="slider")
  v <- total[match(raw$scenario,total$group),]
  saved <- subset(read("paired_power_coverage.csv"),pve=="all" & metric=="power")
  z <- subset(rates,rule=="native" & k=="all" & metric=="power" & method=="slider")
  w <- saved[match(z$scenario,saved$scenario),]
  stopifnot(all(v$net==raw$net_native_cs),all(v$no_call_gain==raw$gross_gain_without_any_call05),
    all(total$net==total$gained-total$lost),all(total$no_call_net==total$no_call_gain-total$no_call_loss),
    all(total$no_call_net==total$no_call_zero_gain+total$no_call_positive_net),
    max(abs(z$gain_pp-w$npmle_minus_additive_pp))<1e-9,
    max(abs(z$lo_pp-w$npmle_minus_additive_lo95_pp))<1e-9,
    max(abs(z$gain_pp-rec$net_pp[match(z$scenario,rec$scenario)]))<1e-9)
  c(list(rates=rates,cs_ledger=total,cs_by_pve=ledger(s$pve),cs_by_k=ledger(s$k),
         cs_by_scenario_pve=ledger(paste(s$scenario,s$pve)),recovery=rec,
         purity_contrasts=read("mix_purity_contrasts.csv")),repeat_coverage(m))
}
