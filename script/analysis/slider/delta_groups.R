# Units and paired block intervals for the verified fixed-prior Slider GTEx scan.
de_tracks <- c("dnase_cluster_pooled","phastcons_100way_element","segmental_duplication")
de_key <- c("gene","tissue","cs","component")
de_sex <- c("Vagina","Uterus","Ovary","Prostate")
de_sign <- function(npos,nneg) {
  # Require at least two low-lfsr tissues in total. Discordant calls stay separate.
  fcase(npos+nneg<2,"other",npos>0 & nneg>0,"mixed",npos>0,"positive",default="negative")
}

de_calls <- function(sets, calls, audit) {
  # The export contains exactly the CS calls. Its audit is essential before using
  # the complement as a comparison group. Match on component as well as CS label.
  stopifnot(nrow(audit)==1L,audit$n_delta_errors==0,audit$n_selected_cs_without_delta==0,
            !anyDuplicated(calls,by=de_key), !anyDuplicated(sets,by=de_key),
            nrow(calls)==audit$n_cs_lfsr05, all(calls$cs_lfsr<.05), all(calls$purity>.5),
            all(abs(1-pmax(calls$cs_p_dominant_like,calls$cs_p_recessive_like)-calls$cs_lfsr)<1e-9))
  idx <- sets[calls,on=de_key,which=TRUE]
  stopifnot(!anyNA(idx), all(sets$n_snps[idx]==calls$n_snps),
            all(sets$lead_snp[idx]==ff_snp_id(calls$lead_snp)))
  sets[,group:="other"]
  sets[idx,group:=ifelse(calls$cs_p_dominant_like>calls$cs_p_recessive_like,"positive","negative")]
  sets
}

de_recur <- function(x,pip_min=0,cutoff=.05) {
  # Use the export's largest-alpha member component per gene, oriented SNP and tissue.
  # The exact counted allele must agree before deduplication. Never count a CS twice.
  stopifnot(!anyDuplicated(x,by=c("gene","snp","tissue")),
            all(x$status %chin% c("ok","forced_delta_zero","zero_mass")))
  x <- x[status=="ok" & is.finite(lfsr) & is.finite(pip) & pip>=pip_min]
  stopifnot(all(x[lfsr<cutoff,direction] %chin% c("positive","negative")))
  y <- x[,.(eligible=.N, positive=sum(lfsr<cutoff & direction=="positive"),
            negative=sum(lfsr<cutoff & direction=="negative"),
            qual_pip=sum(lfsr<cutoff & pip>=.5),
            lead_calls=sum(lead & lfsr<cutoff),lead_tissues=sum(lead)),
         by=.(gene,locus,snp)]
  y <- y[eligible>=2]
  y[,group:=de_sign(positive,negative)]
  y
}

de_unique <- function(x) {
  # A SNP must qualify within a single gene first. Its sign can disagree across genes.
  u <- x[,.(pos=any(group %chin% c("positive","mixed")),neg=any(group %chin% c("negative","mixed")),
            eligible_genes=.N,called_genes=sum(group!="other")),by=variant]
  u[,group:=fcase(pos & neg,"mixed",pos,"positive",neg,"negative",default="other")]
  pieces <- tstrsplit(u$variant,"_",fixed=TRUE,keep=1:2)
  u[,locus:=paste(pieces[[1]],(as.numeric(pieces[[2]])-1)%/%1e6,sep="_")]
  u
}

de_interval <- function(y,B,ok) {
  good <- y[is.finite(y)]
  if (!ok || length(good)<.9*B) return(c(NA_real_,NA_real_))
  unname(quantile(good,c(.025,.975)))
}

de_summary <- function(x,prior,scope,unit,metric,B=1000L,seed=1729L) {
  # One row per unit per annotation, columns value, baseline, group, locus, gene.
  # For unique SNPs baseline is zero and the metric is prevalence, not excess.
  stopifnot(nrow(x)>0,!anyNA(x$locus),!anyNA(x$group),
            all(is.finite(x$value)),all(is.finite(x$baseline)))
  if (unit %chin% c("gene_snp","unique_snp")) {
    # 'any' is a pooled estimate. Include a multi-gene SNP with conflicting
    # directions only once, without assigning it to either concordant sign.
    x <- rbindlist(list(x,x[group!="other"][,group:="any"]))
  }
  part <- x[,.(n=.N,score=sum(value),base=sum(baseline)),by=.(annotation,group,locus)]
  totals <- x[,.(units=.N,genes=uniqueN(gene),blocks=uniqueN(locus),
                 mean_value=mean(value),mean_reference=mean(baseline),
                 estimate_pp=100*mean(value-baseline)),by=.(annotation,group)]
  if (unit=="unique_snp") totals[,genes:=NA_integer_]
  # Resample the union of occupied blocks once, preserving joint contrasts.
  blocks <- sort(unique(part$locus))
  k <- length(blocks)
  set.seed(seed)
  W <- vapply(seq_len(B),function(i) tabulate(sample.int(k,k,replace=TRUE),k),integer(k))
  dim(W) <- c(k,B)
  draws <- matrix(NA_real_,B,nrow(totals))
  for (j in seq_len(nrow(totals))) {
    p <- part[annotation==totals$annotation[j] & group==totals$group[j]]
    w <- W[match(p$locus,blocks),,drop=FALSE]
    draws[,j] <- as.vector(100*crossprod(w,p$score-p$base)/crossprod(w,p$n))
  }
  rows <- list()
  for (j in seq_len(nrow(totals))) {
    g <- totals$group[j]
    others <- if(g=="other") character() else if (g=="positive") c("other","negative") else "other"
    for (ref in c(NA_character_,others)) {
      r <- totals[j]
      v <- draws[,j]
      if (!is.na(ref)) {
        q <- which(totals$group==ref & totals$annotation==r$annotation)
        if (!length(q)) next
        v <- v-draws[,q]
        r[,':='(estimate_pp=estimate_pp-totals$estimate_pp[q],mean_value=NA_real_,mean_reference=NA_real_)]
      }
      r[,':='(comparator=ref,reference_units=if(is.na(ref)) NA_integer_ else totals$units[q],
             reference_blocks=if(is.na(ref)) NA_integer_ else totals$blocks[q])]
      ci <- de_interval(v,B,r$blocks>=2 && (is.na(ref) || r$reference_blocks>=2))
      r[,':='(low_pp=ci[1],high_pp=ci[2],valid_draws=sum(is.finite(v)))]
      rows[[length(rows)+1L]] <- r
    }
  }
  ans <- rbindlist(rows)
  ans[,':='(method=prior,population=scope,analysis_unit=unit,measure=metric)]
  setcolorder(ans,c("method","population","analysis_unit","measure","annotation","group","comparator"))
  ans
}
