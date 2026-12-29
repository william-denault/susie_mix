# Every pair retains the GWAS component in the key. Summarize each batch separately.
cr_key <- c("method","trait","gene","tissue","locus","signal")
cr_cs <- c("gene","tissue","method","model","cs","component")
cr_group <- c("panel","scope","method","trait")
cr_hp <- "purity_gt_0.5"
cr_scopes <- c(cr_hp,"all_reported")

cr_priors <- function(p12) unique(c(p12,5e-6,1e-6))
cr_rescale <- function(h,ratio) (ratio*h)/((1-h)+ratio*h)
cr_se <- function(mass,n) {
  # We sum the influence contributions for the mean within each TSS block.
  g <- sum(n>0)
  if(g<2L) return(NA_real_)
  sqrt(g/(g-1) * sum((mass-n*sum(mass)/sum(n))^2))/sum(n)
}

cr_delta <- function(files) {
  # Optional metadata, never used to select a pair.
  rbindlist(lapply(files,function(path) {
    obj <- readRDS(path)
    stopifnot(isTRUE(obj$metadata$progress$complete), !NROW(obj$errors))
    d <- as.data.table(obj$results)
    stopifnot(all(is.finite(d$cs_lfsr)),
              all(abs(1-pmax(d$cs_p_recessive_like,d$cs_p_dominant_like)-d$cs_lfsr)<1e-7))
    z <- d[,.(gene,tissue,cs,component,model="slider",method=basename(dirname(path)),
              expected_size=n_snps, expected_purity=purity, cs_lfsr,cs_delta_mean,
              delta_sign=fcase(cs_p_dominant_like>cs_p_recessive_like,"positive",
                               cs_p_dominant_like<cs_p_recessive_like,"negative",default="tied"))]
    stopifnot(!anyDuplicated(z,by=cr_cs))
    z
  }))
}

cr_classify <- function(p,original,delta) {
  stopifnot(!anyDuplicated(original,by=cr_cs))
  p[original,on=cr_cs,original_degree:=i.degree]
  stopifnot(!anyNA(p[class!="unpaired",original_degree]))
  # Additional and new are mutually exclusive in the manuscript. Raw class="new"
  # only means the current threshold leaves zero additive sets.
  p[,paper_class:=fcase(class=="unpaired","unpaired",class=="shared","shared",
    model=="additive","additive_unmatched",
    class=="new" & n_additive==0 & original_degree==0,"new",
    additional,"additional",default="other_unmatched")]
  p[,':='(low_purity_overlap=class=="new" & original_degree>0,
          cs_lfsr=NA_real_,cs_delta_mean=NA_real_,delta_sign=NA_character_)]
  if(NROW(delta)) {
    p[delta,on=cr_cs,':='(cs_lfsr=i.cs_lfsr,cs_delta_mean=i.cs_delta_mean,delta_sign=i.delta_sign,
                           expected_size=i.expected_size,expected_purity=i.expected_purity)]
    ix <- p$model=="slider" & p$method %chin% delta$method
    stopifnot(all(p$n_snps[ix]==p$expected_size[ix]),
              all((is.na(p$purity[ix]) & is.na(p$expected_purity[ix])) |
                    abs(p$purity[ix]-p$expected_purity[ix])<1e-6))
    p[,c("expected_size","expected_purity"):=NULL]
  }
  p
}

cr_matched <- function(p,d,h) {
  shared <- p[class=="shared"]
  stopifnot(nrow(shared)==2*nrow(d))
  if(!nrow(d)) return(NULL)
  stopifnot(all(d$same_pair),!anyDuplicated(shared,by=c(cr_key,"model","cs")))
  for (side in c("additive","slider")) {
    key <- c(cr_key,"cs")
    lookup <- setNames(c(cr_key,paste0(side,"_cs")),key)
    z <- shared[model==side]
    i <- z[d,on=lookup,which=TRUE]
    stopifnot(length(i)==nrow(d),!anyNA(i),!anyDuplicated(i))
    z <- z[i]
    if(side=="additive") {
      d[,':='(pair=z$pair,n_common=z$n_common,gwas_bf_mass=z$gwas_bf_mass,jaccard=z$jaccard)]
    } else {
      stopifnot(all(d$pair==z$pair),all(d$n_common==z$n_common),
                all(abs(d$gwas_bf_mass-z$gwas_bf_mass)<1e-8))
      d[,':='(cs_lfsr=z$cs_lfsr,cs_delta_mean=z$cs_delta_mean,delta_sign=z$delta_sign)]
    }
    for (nm in c("status","n_top","alpha_mass","eqtl_bf_mass","lead_in_common",
                 "lead_tied","runner_up_pp","H3","purity","n_snps"))
      set(d,j=paste0(side,"_",nm),value=z[[nm]])
    ok <- which(z$status=="ok")
    stopifnot(all(abs(d[[paste0(side,"_H4")]][ok]-z$H4[ok])<1e-8),
              identical(d[[paste0(side,"_top_snp")]][ok],z$top_snp[ok]),
              all((z$n_top[ok]==1)==!is.na(z$top_snp[ok])))
    set(d,j=paste0(side,"_margin"),value=z$top_pp-z$runner_up_pp)
  }
  d[,':='(lead_group=fcase(is.na(changed_lead),"tied",changed_lead,"changed",default="same"),
          min_H4=pmin(additive_H4,slider_H4),
          additive_candidate_loss=additive_top_pp-additive_top_pp_under_slider,
          slider_candidate_gain=slider_top_pp-slider_top_pp_under_additive)]
  stopifnot(all((d$status=="ok")== (d$additive_status=="ok" & d$slider_status=="ok")),
            all(is.na(d$changed_lead)==(d$additive_lead_tied | d$slider_lead_tied)))
  q <- d[status=="ok"]
  stopifnot(identical(q$switched,q$additive_top_snp!=q$slider_top_snp),
            all((q$min_H4>=h)==(q$transition=="both")),
            all(abs(q$slider_H4-q$additive_H4-q$delta_H4)<1e-8))
  d
}

cr_components <- function(p,h) {
  # A broader comparison at fixed gene, tissue, trait and GWAS component.
  # Retain unmatched sets. Do not treat unassessed counterparts as negatives.
  p[,supported:=status=="ok" & H4>=h]
  audit <- p[,.(attempted=.N, supported=sum(supported),
                median_common=as.numeric(median(n_common)),
                lead_measurable=sum(!is.na(lead_in_common)),
                lead_missing=sum(lead_in_common==FALSE,na.rm=TRUE)),
             by=c(cr_group,"model","paper_class","class","status")]
  x <- p[paper_class!="unpaired"]
  if(!nrow(x)) return(list(coverage=audit))
  counts <- function(z,by) z[,.(attempted=.N,assessed=sum(status=="ok"),
              supported=sum(supported),assessed_blocks=uniqueN(locus[status=="ok"]),
              supported_blocks=uniqueN(locus[supported]),supported_genes=uniqueN(gene[supported])),
              by=by]
  by_model <- c(cr_group,"model")
  cls <- rbindlist(list(
    counts(x,by_model)[,':='(paper_class="all",class="all")],
    counts(x,c(by_model,"paper_class"))[,class:="all"],
    counts(x,c(by_model,"paper_class","class"))),use.names=TRUE)
  cls[,support_rate:=fifelse(assessed>0,supported/assessed,NA_real_)]
  screen <- x[,.(additive_sets=sum(model=="additive"),slider_sets=sum(model=="slider"),
    additive_assessed=sum(model=="additive"&status=="ok"),slider_assessed=sum(model=="slider"&status=="ok"),
    additive_hits=sum(model=="additive"&supported),slider_hits=sum(model=="slider"&supported)),
    by=c("panel","scope",cr_key)]
  # The stronger screen-change label requires full coverage of the other model.
  screen[,outcome:=fcase(
    additive_hits>0 & slider_hits>0,"both",
    slider_hits>0 & additive_sets==0,"slider_only_no_additive_set",
    slider_hits>0 & additive_sets>additive_assessed,"slider_only_incomplete_additive",
    slider_hits>0,"slider_only_other_assessed",
    additive_hits>0 & slider_sets==0,"additive_only_no_slider_set",
    additive_hits>0 & slider_sets>slider_assessed,"additive_only_incomplete_slider",
    additive_hits>0,"additive_only_other_assessed",
    additive_assessed<additive_sets | slider_assessed<slider_sets,"no_hit_incomplete",
    default="no_hit_assessed")]
  hits <- x[supported==TRUE]
  hits[screen,on=c("panel","scope",cr_key),screen_outcome:=i.outcome]
  list(coverage=audit,components=cls,supported=hits,
       screen=screen[,.(units=.N,genes=uniqueN(gene),blocks=uniqueN(locus)),by=c(cr_group,"outcome")])
}

cr_blocks <- function(d,cfg) {
  # Retain block-level counts for exact pooling across traits and batches.
  # Keep the all-lead and lead-specific analyses distinct.
  if(!nrow(d)) return(NULL)
  rbindlist(lapply(cr_priors(cfg$p12),function(new_prior) {
    ratio <- new_prior/cfg$p12
    x <- d[,.(panel,scope,method,trait,lead_group,locus,status,
             a=cr_rescale(additive_H4,ratio),s=cr_rescale(slider_H4,ratio),switched)]
    x[,':='(ok=status=="ok",ah=status=="ok"&a>=cfg$h4_threshold,
            sh=status=="ok"&s>=cfg$h4_threshold)]
    x[,usable:=ah & sh & !is.na(switched)]
    tally <- function(gg) x[,.(attempted=.N,assessed=sum(ok),increased=sum((s>a)[ok]),
      decreased=sum((s<a)[ok]),delta_sum=sum((s-a)[ok]),abs_sum=sum(abs((s-a)[ok])),
      gain=sum(sh & !ah),loss=sum(ah & !sh),both=sum(ah & sh),
      unique_tops=sum(usable),switches=sum(usable & switched)),by=gg]
    groups <- c(cr_group,"locus")
    a <- tally(groups)[,lead_group:="all"]
    rbindlist(list(a,tally(c(groups,"lead_group"))),use.names=TRUE)[,p12:=new_prior]
  }))
}

cr_pool <- function(blocks,plan,cfg) {
  base <- plan[,.(lead_group="all",p12=cr_priors(cfg$p12)),by=cr_group]
  stat <- c("attempted","assessed","increased","decreased","delta_sum","abs_sum",
            "gain","loss","both","unique_tops","switches")
  group <- c(cr_group,"lead_group","p12")
  # Include explicit zeros even if no CS pair was available for a requested trait.
  empty <- copy(base)[,locus:=NA_character_]
  for (k in stat) set(empty,j=k,value=0)
  x <- rbindlist(list(blocks,empty),use.names=TRUE)
  pooled <- copy(x)[,trait:="__panel__"][,lapply(.SD,sum),by=c(group,"locus"),.SDcols=stat]
  x <- rbindlist(list(x,pooled),use.names=TRUE)
  y <- x[,.(attempted=sum(attempted),assessed=sum(assessed),assessed_blocks=sum(assessed>0),
            increased=sum(increased),decreased=sum(decreased),gain=sum(gain),loss=sum(loss),
            both=sum(both),unique_tops=sum(unique_tops),unique_top_blocks=sum(unique_tops>0),
            switches=sum(switches),switch_blocks=sum(switches>0),
            mean_delta_H4=if (sum(assessed)) sum(delta_sum)/sum(assessed) else NA_real_,
            cluster_se_delta_H4=cr_se(delta_sum,assessed),
            equal_block_delta_H4=if (sum(assessed)) mean((delta_sum/assessed)[assessed>0]) else NA_real_,
            mean_abs_delta_H4=if (sum(assessed)) sum(abs_sum)/sum(assessed) else NA_real_),by=group]
  y[,':='(switch_rate=fifelse(unique_tops>0,switches/unique_tops,NA_real_),
          h4_cutoff=cfg$h4_threshold,fitted_prior=p12==cfg$p12)]
  stopifnot(all(y$switches<=y$unique_tops),all(y$unique_tops<=y$both),
            all(y$gain+y$loss+y$both<=y$assessed),all(y$assessed<=y$attempted))
  setorder(y,panel,method,scope,trait,lead_group,-p12)
  y
}
