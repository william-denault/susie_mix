# Read-only review of GTEx MIX 018 report 65958473 and follow-up 65958480.
# Run from the project root after extraction (see README). No fitting.
suppressPackageStartupMessages(library(data.table))
setDTthreads(3L)
args <- commandArgs(TRUE)
stopifnot(length(args)==1L, grepl("^mix18_[a-zA-Z0-9_-]+$", args))
out <- file.path("summary/analysis",args)
if (file.exists(out)) stop("Choose a fresh review ID.")
key <- "e1997c7d83caa2c6e82a0fcef191cbf6"
m <- file.path("summary/susie_mix/iteration_018_snp",key,"tables")
e <- file.path("enrichment/comparison/mix18_segdup",key,"tables")
f <- file.path("enrichment/comparison/mix18_followup",key,"20261225T224609_2437963/tables")
old <- "slider_fit_npmle_unimod/summaries/followup/both/94cfcce881b98d68571164dbf11a29c1/purity_gt_0.5"
stopifnot(readLines(file.path(f,"audit/provenance.txt"),n=1L)==paste("Parent",key))
sources <- character()
rd <- function(d,name,...) {
  p <- file.path(d,paste0(name,".csv"))
  sources <<- union(sources,p)
  fread(p,...)
}
res <- list()
gt <- c("gene","tissue")
id <- c(gt,"cs")
models <- c("additive","mix","npmle","unimodal")
priors <- models[3:4]
dn <- "dnase_cluster_pooled"
cons <- "phastcons_100way_element"
tissues4 <- c("Ovary","Prostate","Uterus","Vagina")
r <- rd(m,"regions")
h <- rd(e,"cs_mask")
ad <- rd(m,"additive_cs")
mx <- rd(m,"mix_cs")
b <- rd(f,"cs/cs_membership")
p <- rd(f,"cs/slider_mix_pairs")
sup <- rd(e,"support")
cs <- rd(e,"cs_counts")
stopifnot(nrow(sup)==1L, sup$matched, sup$regions==398256L,
  nrow(r)==sup$regions, !anyDuplicated(r,by=gt), sum(r$n_snps)==sup$observations,
  uniqueN(r$gene)==sup$genes, all(h$purity>.5), !anyDuplicated(h,by=c(id,"model")),
  !anyDuplicated(p,by=c("method",gt,"slider_cs")), !anyDuplicated(p,by=c("method",gt,"mix_cs")),
  all(p$chosen), !anyDuplicated(b,by=c("method",id)), all(abs(p$nonadditive_share+p$additive_share-1)<1e-8))
for (v in models) {
  stopifnot(nrow(h[model==v])==cs[model==v & cutoff==.5 & rule=="original",sets],
            nrow(h[model==v & n_dup==0])==cs[model==v & cutoff==.5 & rule=="any_member",sets])
}
# The four-way report uses saved additive sets. MIX vs additive also has
# a separate, exhaustive dosage-LD reconstruction from the same fits.
a <- merge(h[model=="additive"],ad,by=id,all=TRUE)
stopifnot(all(a[retained==TRUE,!is.na(n_snps.x)]),all(a[!is.na(n_snps.x),n_snps.x==n_snps.y]),
          !anyNA(a$retained), min(a[!is.na(n_snps.x) & !retained,n_snps.x])>100)
res$dosage <- rd(m,"purity_counts")
res$overlaps <- cbind(rd(m,"totals"),rd(m,"overlaps")[,.(edges=.N,mean_jaccard=mean(jaccard),
       median_jaccard=median(jaccard),identical_sets=sum(jaccard==1))])
res$counts <- cs
res$tissues <- dcast(rd(e,"cs_counts_by_tissue")[rule %chin% c("original","any_member")],
                      rule+tissue~model,value.var="sets")
res$singletons <- h[,.(total=.N, singleton=sum(n_snps==1), clean_singleton=sum(n_snps==1 & n_dup==0),
                       median_size=median(as.numeric(n_snps))),by=model]
# Start with the full paired denominator, including the 0/0 regions.
r <- merge(r,dcast(h,gene+tissue~model,fun.aggregate=length,value.var="cs"),by=gt,all.x=TRUE)
for (v in models) set(r,which(is.na(r[[v]])),v,0L)
stopifnot(all(r$n_mix==r$mix),sum(r$additive)==23895L, sum(r$npmle)==25875L,
          sum(r$n_add_before_purity)==nrow(ad),sum(r$n_mix_before_purity)==nrow(mx))
state <- function(retained,before) fcase(retained>0,"High",before>0,"Low only",default="None")
r[,add_group:=state(additive,n_add_before_purity)]
r[,mix_group:=state(mix,n_mix_before_purity)]
res$origin <- rbindlist(lapply(c("add","mix"),function(v) {
  r[,.(reference=v,regions=.N,additive=sum(additive),mix=sum(mix),npmle=sum(npmle),
       unimodal=sum(unimodal)),by=.(group=get(paste0(v,"_group")))]
}))
# Merge the one-to-one edges. Unsupported edges were never counted as matches.
cols <- c("method",id)
setnames(p,c("slider_cs","changed_lead"),c("cs","mix_lead_change"))
s <- merge(b,p[,c(cols,"mix_cs","mix_lead_change","jaccard","both_clean","nonadditive_share",
                   "dominant_share","recessive_share"),with=FALSE],by=cols,all.x=TRUE)
s <- merge(s,r[,.(gene,tissue,mix_group,add_group,n_mix_before_purity,npmle,unimodal)],by=gt)
stopifnot(nrow(s)==nrow(b), sum(!is.na(s$mix_cs))==nrow(p))
s[,':='(called=cs_lfsr<.05,paired=!is.na(mix_cs),
        precursor=low_purity_overlap & class=="new",four=tissue %chin% tissues4)]
stopifnot(s[precursor==TRUE,all(add_group=="Low only")])
s[,any_call:=any(called),by=.(gene,tissue,method)]
s[,main_subset:=precursor & !paired & !called]
# One signed posterior mean per CS, conditional on membership in this
# single effect's CS. Audit exact zeros from the original case exports.
flags <- rbindlist(lapply(priors,function(v) {
  raw <- rd(file.path("slider_fit_npmle_unimod/summaries",v,"vs_susie1.0/plot"),
            "slider_case_credible_sets")
  stopifnot(all(raw$method==v),all(raw$posterior_record),all(raw$min_obs==5L))
  raw[,.(method,gene,tissue,cs,checked_mean=cs_delta_mean,checked_lfsr=cs_lfsr,
         fixed=cs_forced_mass==1,p_zero=cs_p_additive,
         min_lead=pmin(lead_n0,lead_n1,lead_n2))]
}))
stopifnot(!anyDuplicated(flags,by=cols))
d <- merge(s,flags,by=cols,all.x=TRUE)
d[,zero:=cs_delta_mean==0]
stopifnot(nrow(d)==nrow(s),all(abs(d$cs_delta_mean)<=1),all(d$cs_lfsr>=0 & d$cs_lfsr<=1),
          d[paper_class %chin% c("new","additional"),!anyNA(fixed)],
          d[!is.na(fixed),all(abs(checked_mean-cs_delta_mean)<1e-9 &
                             abs(checked_lfsr-cs_lfsr)<1e-9 & fixed==zero)],
          d[fixed==TRUE,all(p_zero==1 & min_lead<5)], d[zero==TRUE,all(cs_lfsr==1)])
# The right edge +1 belongs to the final bin. All filters use unrounded
# values. Keep unknown zero status distinct from verified fixed zeros.
d[,bin:=findInterval(cs_delta_mean,(-20:20)/20,rightmost.closed=TRUE)-1L]
res$delta_hist <- d[,.(n=.N,zeros=sum(zero),fixed_n=sum(fixed,na.rm=TRUE),
        below01=sum(cs_lfsr<.01),below05=sum(cs_lfsr<.05),below10=sum(cs_lfsr<.1)),
        by=.(method,paper_class,precursor,paired,low_mix=mix_group=="Low only",
             four,dup=n_dup>0,bin)]
stopifnot(all(d$bin %in% 0:39),sum(res$delta_hist$n)==nrow(s),
          sum(res$delta_hist$below05)==sum(s$called))
sets <- list(new=d[paper_class=="new"],precursor=d[precursor==TRUE],
             no_high=d[class=="new"],additional=d[paper_class=="additional"],
             low_mix=d[mix_group=="Low only"],unpaired_mix=d[paired==FALSE],
             shared=d[paper_class=="shared"])
res$delta_summary <- rbindlist(lapply(sets,function(g) {
  rbind(g[,mask:="all"],g[n_dup==0][,mask:="no_segdup"])[,
    .(sets=.N,zeros=sum(zero),verified_fixed=sum(fixed,na.rm=TRUE),
      called05=sum(called),called10=sum(cs_lfsr<.1),called05_four=sum(called & four),
      mean_delta=mean(cs_delta_mean),q05=quantile(cs_delta_mean,.05),
      median=median(cs_delta_mean),q95=quantile(cs_delta_mean,.95),
      median_abs=median(abs(cs_delta_mean)),
      median_abs_uncalled_nonzero=median(abs(cs_delta_mean[!zero & !called])),
      below_neg90=sum(cs_delta_mean< -.9),below_neg90_four=sum(cs_delta_mean< -.9 & four),
      median_min_lead_below_neg90=median(as.numeric(min_lead[cs_delta_mean< -.9]))),
    by=.(method,mask)]
}),idcol="group")
res$by_source <- s[,.(sets=.N,regions=uniqueN(.SD,by=gt),calls=sum(called),with_mix=sum(paired),
                      precursor=sum(precursor)),by=.(method,mix_group),.SDcols=gt]
res$classes <- s[,.(sets=.N,calls=sum(called),called10=sum(cs_lfsr<.1),called_four=sum(four & called),
                    called_negative=sum(called & direction=="negative"),mix_matches=sum(paired),
                    calls_with_mix=sum(called & paired),low_only=sum(precursor)),by=.(method,paper_class)]
res$low_only <- s[precursor==TRUE,.(sets=.N,genes=uniqueN(gene),clean=sum(n_dup==0),any_calls=sum(any_call)),
                    by=.(method,paired,called)]
res$matches <- p[,.(matched=.N,identical=sum(jaccard==1),mean_jaccard=mean(jaccard),
                    median_jaccard=median(jaccard),untied=sum(!is.na(mix_lead_change)),
                    same_lead=sum(!mix_lead_change,na.rm=TRUE)),by=method]
res$low_mix_size <- rbindlist(lapply(priors,function(v) {
  one <- s[method==v & mix_group=="Low only" & n_mix_before_purity==1 & get(v)==1]
  y <- merge(one,mx[retained==FALSE,.(gene,tissue,mix_size=n_snps,recorded=sub("_[ACGT]+$","",lead))],by=gt)
  stopifnot(nrow(one)==nrow(y))
  y[,.(method=v,regions=.N,mix_median=median(mix_size),slider_median=median(n_snps),
       smaller=sum(n_snps<mix_size),same_recorded_lead=sum(lead_snp==recorded))]
}))
# Coding concentration is descriptive. Verify counted alleles for the
# sensitivity restricted to the same unique lead SNP.
w <- s[paired==TRUE]
w[,same:=!is.na(mix_lead_change)&!mix_lead_change]
w[,strong:=nonadditive_share>.5]
w[,agree:=(direction=="positive" & dominant_share>recessive_share) |
          (direction=="negative" & dominant_share<recessive_share)]
for (v in priors) {
  raw <- rd(file.path("slider_fit_npmle_unimod/summaries",v,"vs_susie1.0"),"agreement_cs",
            select=c(id,"purity","model","lead_snp"))
  leads <- merge(w[method==v & same==TRUE,.(gene,tissue,cs,mix_cs)],
                 raw[model=="slider" & purity>.5],by=id)
  leads <- merge(leads,mx[retained==TRUE,.(gene,tissue,mix_cs=cs,lead)],by=c(gt,"mix_cs"))
  stopifnot(nrow(leads)==w[method==v,sum(same)],all(leads$lead==leads$lead_snp))
}
w[,band:=fcase(!called,"other",abs(cs_delta_mean)<=.25,"small",
               abs(cs_delta_mean)<=.5,"intermediate",default="large")]
res$coding <- rbindlist(lapply(c("all","clean","same_lead","other_23"),function(z) {
  g <- switch(z,all=w,clean=w[both_clean==TRUE],same_lead=w[same==TRUE],other_23=w[four==FALSE])
  rbind(g,g[called==TRUE][,band:="called"])[,.(scope=z,n=.N,majority=sum(strong),
    agree=sum(strong & agree),dominant=sum(strong & dominant_share>recessive_share),
    genes=uniqueN(gene[strong]),mean_share=mean(nonadditive_share),median_share=median(nonadditive_share)),
    by=.(method,band)]
}))
# Annotation mass includes the full single-effect posterior. Use an
# influence-function interval clustered by 1 Mb TSS block throughout.
interval <- function(beta,score,block) {
  u <- rowsum(score,block)
  g <- nrow(u)
  se <- sqrt(sum(u^2)*g/(g-1))
  list(blocks=g,estimate=beta,lower=beta-1.96*se,upper=beta+1.96*se)
}
excess <- function(x,block) interval(mean(x),(x-mean(x))/length(x),block)
adjust <- function(d,kind) {
  a <- copy(d)
  a[,stratum:=switch(kind,unadjusted="all",tissue=tissue,size=paste(tissue,n_snps))]
  a[,x:=as.numeric(called)-mean(called),by=stratum]
  a <- a[x!=0]
  a[,y:=pp-mean(pp),by=stratum]
  beta <- with(a,sum(x*y)/sum(x^2))
  c(list(adjustment=kind,n=nrow(a),called=sum(a$called)),
    with(a,interval(beta,x*(y-x*beta)/sum(x^2),locus)))
}
# For unmatched comparisons keep each original matching fixed before masking.
# Removing a counterpart does not turn a previously matched set into a new set.
measures <- c("all","no_segdup")
score_results <- adjustments <- contrasts <- list()
for (z in measures) {
  score <- rd(e,paste0(z,"/cs_scores"))[annotation %chin% c(dn,cons)]
  score[,pp:=100*(full_A-background)]
  stopifnot(!anyDuplicated(score,by=c(id,"model","annotation")))
  for (v in priors) {
    i <- paste(v,z)
    x <- merge(score[model==v],s[method==v,.(gene,tissue,cs,called,paired,precursor,any_call,
                    main_subset,mix_group,add_group)],by=id)
    stopifnot(nrow(x)==2*s[method==v & (z=="all" | n_dup==0),.N])
    y <- score[model=="mix"][!p[method==v,.(gene,tissue,cs=mix_cs)],on=id]
    split_sets <- list(slider=x,called=x[called==TRUE],other=x[called==FALSE],
      slider_unmatched=x[paired==FALSE],mix_unmatched=y,
      precursor=x[precursor==TRUE],precursor_no_mix_no_call=x[main_subset==TRUE],
      precursor_no_mix_no_region_call=x[main_subset==TRUE & !any_call],
      low_mix_no_call=x[mix_group=="Low only" & !called])
    score_results[[i]] <- rbindlist(lapply(split_sets,function(d)
      d[,c(list(method=v,mask=z,sets=.N,genes=uniqueN(gene),posterior=mean(full_A),
               local=mean(background),median_size=median(as.numeric(n_snps))),
           excess(pp,locus)),by=annotation]),idcol="subset")
    adjustments[[i]] <- rbindlist(lapply(c("unadjusted","tissue","size"),function(k)
      x[,c(list(method=v,mask=z),adjust(.SD,k)),by=annotation]))
    both <- rbind(x[paired==FALSE,.(locus,annotation,pp,called=TRUE)],y[,.(locus,annotation,pp,called=FALSE)])
    contrasts[[i]] <- both[,c(list(method=v,mask=z),adjust(.SD,"unadjusted")),by=annotation]
  }
}
res$enrichment <- rbindlist(score_results)
res$unmatched_difference <- rbindlist(contrasts)
setnames(res$unmatched_difference,"called","n_slider")
res$called_difference <- rbindlist(adjustments)
res$matched_enrichment <- rd(f,"cs/slider_minus_mix")[cutoff==.05 & group=="called" &
                           stratum %chin% c("all","same_lead","changed_lead") & estimand=="full"]
orig <- rd(f,"cs/cs_contrasts")[comparison=="slider_vs_local" & score=="full" & subset=="all" &
              group=="low" & ref_group=="other" & cutoff==.05 & annotation %chin% c(dn,cons)]
chk <- merge(orig,res$called_difference[adjustment=="unadjusted"],by=c("method","mask","annotation"))
stopifnot(nrow(chk)==8, max(abs(chk$estimate_pp-chk$estimate))<1e-7,
          max(abs(chk$low95_pp-chk$lower))<1e-7)
res$cs_contrasts <- rd(f,"cs/cs_contrasts")[comparison=="slider_vs_local" & score=="full" &
         subset=="all" & stratification=="lfsr" & (group=="low"|ref_group=="negative")]
res$precursor_pairs <- rd(f,"cs/cs_estimates")[comparison=="slider_vs_low_purity_additive" &
      score=="full" & subset=="low_purity_only_region" & stratification=="all"]
# Same additive precursor, including low-purity sets, on the unmasked archive.
# Discarded components have no member-level masked rescores in this transfer.
arc <- rd(file.path(dirname(old),"all_reported"),"enrichment_signals",
          select=c("method",id,"model","annotation","full_A","background","purity"))
arc <- arc[annotation %chin% c(dn,cons)]
before <- arc[model=="additive",.(gene,tissue,method,old_additive_cs=cs,annotation,
                                 previous=full_A,previous_bg=background,previous_purity=purity)]
after <- arc[model=="slider",.(gene,tissue,method,cs,annotation,full_A,background)]
pairs <- merge(s[precursor==TRUE & !is.na(old_additive_cs)],after,by=c("method",id))
pairs <- merge(pairs,before,by=c("method",gt,"old_additive_cs","annotation"))
stopifnot(all(pairs$previous_purity<=.5),all(abs(pairs$previous_bg-pairs$background)<1e-8))
res$precursor_check <- rbind(pairs[,subset:="all"],
  pairs[main_subset==TRUE][,subset:="precursor_no_mix_no_call"])[,
  c(list(n=.N,slider=mean(full_A),additive=mean(previous),background=mean(background)),
    excess(100*(full_A-previous),locus)),by=.(method,subset,annotation)]
check <- merge(res$precursor_check[subset=="all"],res$precursor_pairs[mask=="all"],
               by=c("method","annotation"))
stopifnot(nrow(check)==4L,all(check$n==check$sets),max(abs(check$estimate-check$estimate_pp))<1e-7)
res$recurrence <- rd(f,"recurrence/cs_lead_stats")[weighting=="gene_snp" & cutoff==.05]
res$pips <- rbindlist(lapply(measures,function(z) rd(e,paste0(z,"/pip_ge_090"))[,mask:=z]))
res$mpra <- rd(e,"mpra_cs")[selection %chin% c("member","member_clean_cs")]
res$shared_regions <- rbindlist(lapply(measures,function(z) rd(e,paste0(z,"/cs_shared_regions"))[,mask:=z]))

# Fixed four-way matches and the larger screen have different denominators.
q <- rd(f,"coloc/four_model_delta_and_mask")
stopifnot(nrow(q)==3746L, all(q$scope=="purity_gt_0.5"),
          !anyDuplicated(q,by=c(gt,"trait","signal","additive_cs")))
res$fixed_coloc <- rbindlist(lapply(measures,function(z) {
  t <- if (z=="all") q else q[all_sets_clean & assessable_after_mask]
  cols <- paste0(models,if(z=="all") "_H4" else "_clean_H4")
  rbind(t,copy(t)[,trait:="all"])[,{
    hit <- as.matrix(.SD[,cols,with=FALSE])>=.8
    c(list(mask=z,n=.N,blocks=uniqueN(locus),shared=sum(rowSums(hit)==4),
           any_hit=sum(rowSums(hit)>0)),setNames(as.list(colSums(hit)),models))
  },by=trait,.SDcols=c("locus",cols)]
}))
res$switches <- q[all_supported & all_unique & npmle_top_snp!=mix_top_snp]
res$matched_hits <- q[pmax(additive_H4,mix_H4,npmle_H4,unimodal_H4)>=.8]
new <- rd(f,"coloc/coloc_pairs")[scope=="purity_gt_0.5"]
old_hp <- rd(old,"coloc_pairs")[class!="unpaired"]
keys <- c(id,"trait","signal")
aa <- merge(new[model=="additive"],old_hp[method=="npmle" & model=="additive"],by=keys,all=TRUE)
stopifnot(nrow(aa)==23794L,all(aa$status.x==aa$status.y),identical(is.na(aa$H4.x),is.na(aa$H4.y)),
          all(abs(aa$H4.x-aa$H4.y)<1e-8,na.rm=TRUE))
slider <- old_hp[model=="slider"]
xx <- merge(slider,s[,.(method,gene,tissue,cs,cs_lfsr,cs_delta_mean,paper_class,precursor,n_dup)],by=c("method",id))
stopifnot(nrow(xx)==nrow(slider))
xx[,model:=method]
take <- c(keys,"model","n_snps","purity","status","H4","top_snp","top_pp")
all_cs <- rbind(new[,..take],xx[,..take])
stopifnot(all(is.finite(all_cs$H4)==(all_cs$status=="ok")), !anyDuplicated(all_cs,by=c(keys,"model")))
pooled <- function(d) rbind(d,copy(d)[,trait:="all"])
res$screen <- pooled(all_cs)[,.(tested=.N,assessable=sum(is.finite(H4)),
          supported=sum(H4>=.8,na.rm=TRUE),rate=mean(H4>=.8,na.rm=TRUE)),by=.(model,trait)]
res$screen_classes <- pooled(xx)[,.(assessable=sum(is.finite(H4)),supported=sum(H4>=.8,na.rm=TRUE)),
                                     by=.(model,trait,paper_class)]
res$slider_hits <- xx[H4>=.8, c(take,"cs_lfsr","cs_delta_mean","n_dup","paper_class","precursor"),with=FALSE]
# Case list contains the best assessable component for each model within
# each gene, tissue, trait and GWAS component. Never replace missing H4 by zero.
unit <- c(gt,"trait","signal")
# Sensitivity for the broader screen only. Remove whole sets and keep the
# original H4. Only the separate four-way matched analysis re-evaluates H4.
masked <- merge(all_cs,h[,.(gene,tissue,cs,model,n_dup,size_check=n_snps,purity_check=purity)],
                by=c(id,"model"),all.x=TRUE)
stopifnot(nrow(masked)==nrow(all_cs),!anyNA(masked$n_dup),all(masked$n_snps==masked$size_check),
          all(abs(masked$purity-masked$purity_check)<1e-8))
screens <- list(all=masked,no_segdup=masked[n_dup==0])
res$screen_detail <- rbindlist(lapply(screens,function(g) {
  pooled(g)[,.(assessable=sum(is.finite(H4)),supported=sum(H4>=.8,na.rm=TRUE),
               genes=uniqueN(gene[is.finite(H4) & H4>=.8]),
               rate=mean(H4>=.8,na.rm=TRUE)),by=.(model,trait)]
}),idcol="mask")
res$screen_hits <- rbindlist(lapply(screens,function(g) {
  u <- g[H4>=.8]
  # This archive has at most one supported CS per model and unit.
  stopifnot(!anyDuplicated(u,by=c(unit,"model")))
  dcast(u,gene+tissue+trait+signal~model,value.var="cs",fun.aggregate=length)
}),idcol="mask")
res$screen_changes <- rbindlist(lapply(models[-1],function(v) {
  pooled(res$screen_hits)[,.(model=v,shared=sum(additive==1 & get(v)==1),
    gained=sum(additive==0 & get(v)==1),lost=sum(additive==1 & get(v)==0)),by=.(mask,trait)]
}))
check <- merge(res$screen_detail,res$screen_changes,by=c("mask","trait","model"))
check <- merge(check,res$screen_detail[model=="additive",.(mask,trait,baseline=supported)],
               by=c("mask","trait"))
stopifnot(all(check$supported==check$shared+check$gained),
          all(check$baseline==check$shared+check$lost))
best <- unique(all_cs[is.finite(H4)][order(-H4)], by=c(unit,"model"))
case <- dcast(best,gene+tissue+trait+signal~model,value.var="H4")
case <- case[pmax(additive,mix,npmle,unimodal,na.rm=TRUE)>=.8]
case <- merge(case,res$slider_hits[model=="npmle",.(gene,tissue,trait,signal,cs,cs_lfsr,
                   paper_class,top_snp,top_pp,n_dup)],by=unit,all.x=TRUE)
res$cases <- case[order(trait,gene,tissue)]
res$examples <- new[(gene=="ITGAD" & tissue=="Liver" & trait=="platelet_count") |
                    (gene=="RAB24" & tissue=="Blood Vessel" & trait=="ad") |
                    (gene=="CTSH" & tissue=="Muscle" & trait=="ad"),..take]
res$examples <- rbind(res$examples,xx[(gene=="ITGAD" & tissue=="Liver" & trait=="platelet_count") |
                    (gene=="RAB24" & tissue=="Blood Vessel" & trait=="ad") |
                    (gene=="CTSH" & tissue=="Muscle" & trait=="ad"),..take])
res$examples <- merge(res$examples,mx[retained==TRUE,.(gene,tissue,cs,model="mix",
                dominant_share,recessive_share)],by=c(id,"model"),all.x=TRUE)
stopifnot(all(res$fixed_coloc[trait=="all",n]==c(3746,2902)),
          all(res$screen[trait=="all"][match(models,model),assessable]==c(4022,3951,4344,4338)),
          nrow(res$cases)==uniqueN(res$cases,by=unit))
res$input_manifest <- data.table(path=sources,md5=unname(tools::md5sum(sources)))
stopifnot(!anyNA(res$input_manifest$md5))
dir.create(out,recursive=TRUE)
for (nm in names(res)) fwrite(res[[nm]],file.path(out,paste0(nm,".csv")),na="NA")
capture.output(sessionInfo(),file=file.path(out,"session.txt"))
print(res$origin)
print(res$fixed_coloc)
message("Tables in ",out)
