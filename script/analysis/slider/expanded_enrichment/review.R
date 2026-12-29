# Supplemental estimates. Primary paired intervals are in the engine's bootstrap tables.
# The secondary tables use TSS-block robust standard errors for paired means.
exp_mean <- function(x, y, block) {
  ok <- is.finite(x) & is.finite(y)
  a <- x[ok]; b <- y[ok]
  d <- a-b
  n <- length(d)
  if(n==0L) return(list(eligible=length(x), measured=0L,blocks=0L,mean_slider=NA_real_,
    mean_reference=NA_real_,difference=NA_real_,lo95=NA_real_,hi95=NA_real_,p=NA_real_,
    higher=0L,lower=0L,equal_block_difference=NA_real_))
  total <- rowsum(matrix(d),block[ok])[,1]
  sizes <- rowsum(matrix(rep(1,n)),block[ok])[,1]
  g <- length(total)
  mu <- mean(d)
  se <- if(g>1) sqrt(g/(g-1)*sum((total-mu*sizes)^2))/n else NA_real_
  list(eligible=length(x),measured=n,blocks=g,mean_slider=mean(a),mean_reference=mean(b),
       difference=mu,lo95=mu-1.96*se,hi95=mu+1.96*se,
       p=if(is.finite(se) && se>0 && g>=10) 2*pnorm(-abs(mu/se)) else NA_real_,
       higher=sum(d>0),lower=sum(d<0),equal_block_difference=mean(total/sizes))
}

exp_labels <- function(s,old) {
  stopifnot(!anyDuplicated(s,by=de_key),!anyDuplicated(old,by=de_key))
  s[old,on=de_key,original_degree:=i.degree]
  stopifnot(!anyNA(s$original_degree),all(is.finite(s$cs_lfsr)),all(s$purity>.5))
  s[,paper_class:=fcase(class=="shared","shared",
     class=="new" & original_degree==0,"new",additional,"additional",default="other_unmatched")]
  s
}

# Compare within each 1-Mb block jointly, retaining different denominators.
exp_contrast <- function(x,y,id) {
  ok <- is.finite(x) & !is.na(y)
  x <- x[ok]; y <- y[ok]; id <- id[ok]
  a <- x[y]; b <- x[!y]
  n1 <- length(a); n2 <- length(b)
  score <- if(n1 && n2) ifelse(y,(x-mean(a))/n1,-(x-mean(b))/n2) else numeric()
  g <- uniqueN(id)
  diff <- if(n1 && n2) mean(a)-mean(b) else NA_real_
  se <- if(length(score) && uniqueN(id[y])>=2 && uniqueN(id[!y])>=2)
    sqrt(g/(g-1)*sum(rowsum(matrix(score),id)^2)) else NA_real_
  list(n=n1,n_reference=n2,blocks=g,difference=diff,lo95=diff-1.96*se,hi95=diff+1.96*se)
}

exp_cs_tables <- function(hp,old,prior,dest,strict) {
  gettab <- function(dir,file) fread(file.path(dir,paste0(file,".csv")))[method==prior]
  s <- gettab(hp,"signals")[model=="slider"&class!="unpaired"]
  pre <- gettab(old,"signals")[model=="slider"]
  s <- exp_labels(s,pre)
  f <- gettab(hp,"enrichment_signals")[model=="slider"&class!="unpaired"]
  f[s,on=de_key,paper_class:=i.paper_class]
  p <- gettab(hp,"enrichment_pairs")
  p[s,on=.(gene,tissue,slider_cs=cs),':='(cs_lfsr=i.cs_lfsr,direction=i.direction,any_segdup=i.any_segdup)]
  stopifnot(!anyNA(p$cs_lfsr),!anyNA(f$paper_class),!anyNA(s$any_segdup))
  p[,lead_group:=fcase(is.na(changed_lead),"tied",changed_lead,"changed",default="unchanged")]
  if(strict) {
    npmle <- prior=="npmle"
    assay <- p[annotation=="siraj_emvar" & lead_group=="changed"]
    stopifnot(nrow(s)==if(npmle) 25875 else 25865, nrow(assay)==if(npmle) 875 else 865,
              sum(is.finite(assay$delta_lead))==if(npmle) 203 else 199,
              sum(s$cs_lfsr < .05)==if(npmle) 1307 else 1148)
    if(npmle) stopifnot(sum(s$paper_class=="shared")==23265,sum(s$paper_class=="new")==325,
                        sum(s$paper_class=="additional")==2209,sum(s$cs_lfsr<.10)==2034,
                        sum(assay$delta_lead>0,na.rm=TRUE)==43,sum(assay$delta_lead<0,na.rm=TRUE)==33)
  }
  fu_csv(s,file.path(dest,"slider_sets.csv"))
  fu_csv(p[lead_group=="changed"],file.path(dest,"changed_leads.csv"))
  # Same eQTL pair with an unrelated tissue's cCRE track for a specificity check.
  relevant <- p[annotation=="encode_accessible"]
  if(nrow(relevant)) {
    control <- p[annotation=="encode_mismatched"]
    keys <- c("gene","tissue","pair")
    stopifnot(!anyDuplicated(relevant,by=keys),!anyDuplicated(control,by=keys))
    relevant[control,on=keys,sham:=i.delta_A]
    stopifnot(!anyNA(relevant$sham))
    fu_csv(relevant[,exp_mean(delta_A,sham,locus),by=lead_group],file.path(dest,"tissue_specificity.csv"))
  }
  coverage <- p[,.(pairs=.N,scoreable=sum(is.finite(delta_score)),full=sum(is.finite(delta_A)),
     both_leads=sum(is.finite(delta_lead)),mean_mass_slider=mean(slider_mass),
     mean_mass_additive=mean(additive_mass),moved=sum(is.finite(observed_change_fraction)),
     mean_movement_observed=mean(observed_change_fraction,na.rm=TRUE),
     well_measured_moves=sum(observed_change_fraction>=.8,na.rm=TRUE)),
     by=.(annotation,tissue,lead_group)]
  fu_csv(coverage,file.path(dest,"coverage.csv"))
  rows <- list()
  for(cut in c(.05,.10)) {
    p[,call:=ifelse(cs_lfsr<cut,direction,"other")]
    f[,call:=ifelse(cs_lfsr<cut,direction,"other")]
    for(mask in c("all","slider_no_segdup_member")) {
      q <- if(mask=="all") p else p[any_segdup==FALSE]
      b <- if(mask=="all") f else f[any_segdup==FALSE]
      pair_summary <- function(x,byvars) {
        ans <- rbindlist(list(
          x[,c(list(metric="lead"),exp_mean(slider_lead_A,additive_lead_A,locus)),by=byvars],
          x[,c(list(metric="component"),exp_mean(slider_score,additive_score,locus)),by=byvars]))
        ans[,comparison:="slider_minus_susie10"]
      }
      tab <- rbindlist(list(
        pair_summary(q,c("annotation","call")),
        pair_summary(q,c("annotation","lead_group")),
        pair_summary(q,c("annotation","lead_group","call")),
        pair_summary(q,c("annotation")),
        b[,c(list(metric="component",comparison="slider_minus_local"),
             exp_mean(score,background,locus)),by=.(annotation,paper_class)],
        b[,c(list(metric="component",comparison="slider_minus_local"),
             exp_mean(score,background,locus)),by=.(annotation,call)],
        b[,c(list(metric="component",comparison="slider_minus_local"),
             exp_mean(score,background,locus)),by=.(annotation,paper_class,call)]),fill=TRUE)
      tab[,':='(cutoff=cut,mask=mask)]
      rows[[length(rows)+1L]] <- tab
    }
  }
  tab <- rbindlist(rows)
  # Rows pooled over signs are independent of the cutoff. Retain one copy.
  tab[is.na(call),cutoff:=NA_real_]
  tab <- unique(tab)
  tab[,q_bh:=p.adjust(p,"BH"),by=.(comparison,metric,mask)]
  fu_csv(tab,file.path(dest,"strata.csv"))
  csdiff <- rbindlist(lapply(c("new","additional","additional_disjoint"),function(cl) {
    g <- if(cl=="additional_disjoint") f[paper_class=="shared" |
                      (paper_class=="additional"&degree==0)] else f[paper_class %in% c(cl,"shared")]
    g[,c(list(comparison=paste0(cl,"_vs_shared")),exp_contrast(excess,paper_class!="shared",locus)),by=annotation]
  }))
  fu_csv(csdiff,file.path(dest,"classes_vs_shared.csv"))
  signdiff <- rbindlist(lapply(c(.05,.10),function(cut)
    f[cs_lfsr<cut,c(list(cutoff=cut),exp_contrast(excess,direction=="negative",locus)),by=annotation]))
  fu_csv(signdiff,file.path(dest,"negative_vs_positive.csv"))
}

exp_recurrent <- function(hp,prior,dest,strict) {
  x <- fread(file.path(hp,"member_scores.csv"))[method==prior]
  keys <- c("gene","locus","snp")
  names <- grep("^track_",colnames(x),value=TRUE)
  stopifnot(length(names)>0,!anyDuplicated(x,by=c("gene","tissue","snp")))
  x <- x[status=="ok" & is.finite(pip) & is.finite(lfsr)]
  x[,variant:=ff_snp_id(snp)]
  ids <- unique(x[,.(variant,snp)])
  stopifnot(!anyDuplicated(ids$variant))
  # Tissue-specific tracks are averaged over measured, eligible tissues per gene-SNP.
  # Then assign one vote per distinct SNP across genes, with mixed signs kept separate.
  means <- x[,lapply(.SD,mean,na.rm=TRUE),by=keys,.SDcols=names]
  means[ids,on="snp",variant:=i.variant]
  ans <- lapply(c(.05,.10),function(cut) {
    z <- de_recur(x,cutoff=cut)
    z[ids,on="snp",variant:=i.variant]
    u <- de_unique(z)
    if(strict && prior=="npmle" && cut==.05)
      stopifnot(nrow(z)==126900,sum(z$group!="other")==3935,nrow(u)==101461,
                sum(u$group!="other")==3577)
    # Assign annotation means using exactly the eligible gene-SNP pairs.
    good <- means[z,on=keys,nomatch=0]
    a <- good[,lapply(.SD,mean,na.rm=TRUE),by=variant,.SDcols=names]
    a[u,on="variant",':='(group=i.group,locus=i.locus)]
    stopifnot(nrow(a)==nrow(u),!anyNA(a$group))
    value <- melt(a,id.vars=c("variant","group","locus"),measure.vars=names,
                  variable.name="annotation",variable.factor=FALSE)
    value[,annotation:=sub("^track_","",annotation)]
    out <- value[,.(eligible=.N,measured=sum(is.finite(value)),
                   mean_score=mean(value,na.rm=TRUE),blocks=uniqueN(locus[is.finite(value)])),
                by=.(annotation,group)]
    out[,cutoff:=cut]
    diffs <- rbindlist(lapply(c("any","negative","positive","mixed"),function(kind) {
      selected <- if(kind=="any") value else value[group %in% c(kind,"other")]
      selected[,c(list(comparison=paste0(kind,"_vs_other"),cutoff=cut),
                   exp_contrast(value,group!="other",locus)),by=annotation]
    }))
    list(groups=out,differences=diffs)
  })
  fu_csv(rbindlist(lapply(ans,"[[","groups")),file.path(dest,"recurrent_snps.csv"))
  fu_csv(rbindlist(lapply(ans,"[[","differences")),file.path(dest,"recurrent_contrasts.csv"))
}

expanded_review <- function(plan,strict=TRUE) {
  hp <- file.path(plan$dir,fu_scopes[2])
  old <- file.path(plan$dir,fu_scopes[1])
  stats <- fread(file.path(plan$dir,"run_summary.csv"))
  if(strict) stopifnot(all(stats$comparable==398256L*length(plan$methods)))
  for(prior in plan$methods) {
    label <- if(prior=="npmle") "primary_npmle_vs_susie1.0" else "sensitivity_unimodal_vs_susie1.0"
    dest <- file.path(plan$dir,"review",label)
    dir.create(dest,recursive=TRUE,showWarnings=FALSE)
    exp_cs_tables(hp,old,prior,dest,strict)
    exp_recurrent(hp,prior,dest,strict)
    message("Verified expanded analysis ",prior)
  }
  writeLines(c(plan$key,capture.output(sessionInfo())),file.path(plan$dir,"review","session.txt"))
}
