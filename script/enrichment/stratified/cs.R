# CS-level stratification of the four-method matched sample. Requires data.table.
# Signal classes and one-to-one assignments stay fixed before masking. Where
# the estimand is paired, both CSs must survive. The two Slider comparisons
# reuse additive CSs and must never be pooled as independent observations.
cs_tracks <- c("dnase_cluster_pooled", "phastcons_100way_element", "segmental_duplication")
cs_priors <- c("npmle", "unimodal")
cs_key <- c("method", "gene", "tissue", "cs")
cs_pair_key <- c("method", "gene", "tissue", "pair")
cs_thresholds <- c(.01, .05, .10)

cs_match_ids <- function(ids) {
  # The same b38 identifier can have a PLINK counted allele appended.
  pattern <- paste0("^(?:chr)?((?:[1-9]|1[0-9]|2[0-2]|X|Y|MT?)_[1-9][0-9]*_",
                    "([ACGT]+)_(?!\\2_)([ACGT]+)_b38)(?:_(?:\\2|\\3))?$")
  stopifnot(!anyNA(ids), all(grepl(pattern, ids, perl=TRUE)))
  sub(pattern, "chr\\1", ids, perl=TRUE)
}

# Accept either the verified release tables (including extracted review.zip)
# or sd_sets from the worker chunks. In the former, each cs_scores.csv already
# contains scores conditional on the appropriate posterior and background.
cs_read_sets <- function(sets) {
  if (!is.character(sets)) return(as.data.table(sets))
  stopifnot(length(sets)==1L)
  z <- fread(file.path(sets, "cs_mask.csv"))
  ids <- c("gene", "tissue", "model", "cs")
  stopifnot(!anyDuplicated(z, by=ids))
  for (scope in c("all", "no_segdup")) {
    masked <- scope=="no_segdup"
    scores <- fread(file.path(sets, scope, "cs_scores.csv"))
    keys <- c(ids, "locus", "n_snps")
    keep <- if (masked) which(z$n_dup==0) else seq_len(nrow(z))
    prefix <- if (masked) "clean_" else ""
    tracks <- if (masked) cs_tracks[1:2] else cs_tracks
    stopifnot(nrow(scores)==length(keep)*length(tracks),
              !anyDuplicated(scores, by=c(ids,"annotation")))
    for (k in tracks) {
      d <- scores[annotation==k]
      i <- d[z[keep], on=keys, which=TRUE]
      stopifnot(length(i)==nrow(d), !anyNA(i), all(abs(d$purity[i]-z$purity[keep])<1e-8))
      set(z, keep, paste0(prefix,k), d$full_A[i])
      set(z, keep, paste0("bg_",prefix,k), d$background[i])
      if (!masked) set(z, keep, paste0("lead_",k), d$lead_A[i])
    }
  }
  z
}

cs_archive <- function(run) {
  fields <- c(cs_key, "component","locus","model","class","pair","degree",
              "additional","changed_lead","n_snps","purity","lead_snp",
              "lead_tied","annotation","full_A","background","lead_A")
  read <- function(scope) {
    z <- fread(file.path(run,scope,"enrichment_signals.csv"), select=fields)
    z[annotation %chin% cs_tracks]
  }
  list(hp=read("purity_gt_0.5"), original=read("all_reported"))
}

# Build one row per Slider CS on the common support. Keep indices of the
# original score rows so repeated annotation or tissue analyses cannot
# change the matching. The all-purity assignment need not match the HP one.
cs_metadata <- function(z, delta, archive) {
  key <- c("gene","tissue","model","cs")
  stopifnot(!anyDuplicated(z,by=key), all(z$purity>.5), !anyNA(z$lead_tied),
            all(z$n_dup>=0 & z$n_dup<=z$n_snps),
            "segmental_duplication" %in% names(z),
            all(abs(z$mass_clean+z$segmental_duplication-1)<=1.1e-6),
            all(z$mass_clean[z$n_dup==0]>0 & z$mass_clean[z$n_dup==0]<=1+1e-6),
            !any(z$lead_dup[z$n_dup==0]))
  hp <- archive$hp[annotation==cs_tracks[1] & class!="unpaired"]
  original <- archive$original[annotation==cs_tracks[1] & class!="unpaired"]
  stopifnot(!anyDuplicated(hp,by=c(cs_key,"model")),
            !anyDuplicated(original,by=c(cs_key,"model")))
  ss <- which(z$model %chin% cs_priors)
  req <- z[ss, .(method=model,gene,tissue,cs)]
  s <- hp[model=="slider"][req,on=cs_key]
  old <- original[model=="slider"][req,on=cs_key]
  stopifnot(nrow(s)==length(ss), !anyNA(s$class), !anyNA(old$class),
            all(s$component==old$component), all(s$purity>.5), all(s$n_snps==z$n_snps[ss]),
            all(abs(s$purity-z$purity[ss])<1e-8), all(s$lead_tied==z$lead_tied[ss]),
            all(s$lead_tied | s$lead_snp==cs_match_ids(z$lead[ss])))
  if ("locus" %in% names(z)) stopifnot(all(s$locus==z$locus[ss]))
  # Check completeness and orientation before assigning a non-call. An
  # export containing only significant sets must fail this lookup.
  delta <- as.data.table(delta)
  ids <- c(cs_key, "component")
  stopifnot(!anyDuplicated(delta, by=ids))
  d <- delta[req[,component:=s$component],on=ids]
  stopifnot(nrow(d)==nrow(s),
            all(c("cs_lfsr","cs_p_dominant_like","cs_p_recessive_like") %in% names(d)))
  if ("n_snps" %in% names(d)) stopifnot(all(d$n_snps==s$n_snps))
  if ("purity" %in% names(d)) stopifnot(all(abs(d$purity-s$purity)<1e-8))
  if ("lead_snp" %in% names(d)) stopifnot(all(s$lead_tied | cs_match_ids(d$lead_snp)==s$lead_snp))
  pos <- d$cs_p_dominant_like
  neg <- d$cs_p_recessive_like
  stopifnot(all(pos>=0 & neg>=0 & pos+neg<=1+1e-8),
            all(d$cs_lfsr>=0 & d$cs_lfsr<=1+1e-8),
            all(abs(d$cs_lfsr-(1-pmax(pos,neg)))<1e-8))
  s[, ':='(slider_row=ss, cs_lfsr=d$cs_lfsr,
           direction=fcase(pos>neg,"positive",neg>pos,"negative",default="tie"),
           original_degree=old$degree, original_pair=old$pair,
           n_dup=z$n_dup[ss], mass_clean=z$mass_clean[ss])]
  if ("cs_delta_mean" %in% names(d)) {
    stopifnot(all(is.finite(d$cs_delta_mean)), all(abs(d$cs_delta_mean)<=1+1e-8))
    s[,cs_delta_mean:=d$cs_delta_mean]
  }
  # "New" requires no high-purity comparator in the region AND no
  # overlap with even a low-purity additive CS. Keep a residual category.
  s[,paper_class:=fcase(class=="shared","shared", class=="new" & original_degree==0,"new",
                        additional,"additional", default="other_unmatched")]
  s[,low_purity_overlap:=degree==0 & original_degree>0]
  add <- hp[model=="additive" & class=="shared"]
  prev <- original[model=="additive" & class=="shared"]
  stopifnot(!anyDuplicated(add,by=cs_pair_key), !anyDuplicated(prev,by=cs_pair_key))
  m <- add[s,on=cs_pair_key]
  a <- z[m[,.(gene,tissue,model="additive",cs)],on=key,which=TRUE]
  shared <- s$class=="shared"
  stopifnot(all(!is.na(a)==shared), all(m$n_snps[shared]==z$n_snps[a[shared]]),
            all(abs(m$purity[shared]-z$purity[a[shared]])<1e-8),
            all(m$lead_tied[shared]==z$lead_tied[a[shared]]),
            all(m$lead_tied[shared] | m$lead_snp[shared]==cs_match_ids(z$lead[a[shared]])))
  s[, ':='(additive_row=a, additive_cs=m$cs, additive_n_dup=z$n_dup[a],
           additive_lead_tied=m$lead_tied,
           lead_group=fcase(!shared,"unpaired", is.na(changed_lead),"tied_lead",
                            changed_lead,"changed_lead", default="same_lead"))]
  stopifnot(all(is.na(s$changed_lead[shared])==(s$lead_tied[shared] | m$lead_tied[shared])))
  untied <- shared & !is.na(s$changed_lead)
  stopifnot(all(s$changed_lead[untied]==(s$lead_snp[untied]!=m$lead_snp[untied])))
  original_add <- prev[old,on=cs_pair_key]
  stopifnot(all(!is.na(original_add$cs)==(old$class=="shared")))
  s[, ':='(old_additive_cs=original_add$cs, old_additive_purity=original_add$purity,
           old_additive_tied=original_add$lead_tied, old_additive_size=original_add$n_snps)]
  stopifnot(all(!s$low_purity_overlap | is.na(s$old_additive_cs) | s$old_additive_purity<=.5))
  s[,region:=.GRP,by=.(gene,tissue)]
  s[]
}

# The four-model chunks retain only high-purity sets. For the historical
# one-to-one low-purity partners, read just the required additive genes.
# Reuse both the gene file and SNP annotations across the two Slider priors.
cs_previous_mask <- function(s, z, archive, run) {
  n <- nrow(s)
  tracks <- cs_tracks[1:2]
  full <- lead <- matrix(NA_real_,n,length(tracks),dimnames=list(NULL,tracks))
  n_dup <- rep(NA_integer_,n)
  mass <- rep(NA_real_,n)
  prev <- which(s$low_purity_overlap & !is.na(s$old_additive_cs))
  if (!length(prev)) return(NULL)
  pointer <- file.path(dirname(run),"latest_verified.txt")
  stopifnot(identical(normalizePath(run,mustWork=TRUE),
                      normalizePath(trimws(readLines(pointer,warn=FALSE)),mustWork=TRUE)))
  annotate <- mix18_bed_reader(mix18_bed_spec(pointer))
  requested <- s[prev,.(method,gene,tissue,cs=old_additive_cs)]
  stopifnot(!anyDuplicated(requested,by=cs_key),
            all(nzchar(requested$gene)),!any(grepl("[/\\\\]",requested$gene)))
  expected <- lapply(cs_tracks,function(k) {
    a <- archive$original[annotation==k & model=="additive" & class=="shared"]
    d <- a[requested,on=cs_key]
    stopifnot(nrow(d)==length(prev),all(d$pair==s$original_pair[prev]),all(d$purity<=.5))
    d
  })
  expected_full <- do.call(cbind,lapply(expected,"[[","full_A"))
  expected_bg <- do.call(cbind,lapply(expected,"[[","background"))
  expected_lead <- do.call(cbind,lapply(expected,"[[","lead_A"))
  # Preserve the verified assignment even if another additive CS also overlaps.
  ref <- expected[[1]]
  genes <- split(seq_along(prev),requested$gene)
  message("Checking ",length(prev)," low-purity comparisons from ",length(genes)," additive genes.")
  for (h in seq_along(genes)) {
    gene_name <- names(genes)[h]
    file <- file.path("results",paste0(gene_name,".rds"))
    if (!file.exists(file)) file <- file.path("results","susie_1_0","fits",basename(file))
    baseline <- readRDS(file)
    stopifnot(is.list(baseline),!is.null(names(baseline)),!anyDuplicated(names(baseline)))
    ids <- genes[[h]]
    for (ii in split(ids,requested$tissue[ids])) {
      tissue_name <- requested$tissue[ii[1L]]
      f <- ff_details(ff_extract(baseline[[tissue_name]],"additive",NULL))
      if (!identical(f$status,"ok") || !nrow(f$cs))
        stop("No additive CSs for ",gene_name," / ",tissue_name)
      j <- match(ref$cs[ii],f$cs$cs)
      stopifnot(!anyNA(j), all(f$cs$component[j]==ref$component[ii]),
                all(f$cs$n_snps[j]==ref$n_snps[ii]),all(f$cs$lead_tied[j]==ref$lead_tied[ii]),
                all(f$cs$lead_snp[j]==ref$lead_snp[ii]),all(abs(f$cs$purity[j]-ref$purity[ii])<1e-8))
      ann <- annotate(f$snps)[,cs_tracks,drop=FALSE]
      stopifnot(identical(rownames(ann),f$snps),!anyNA(ann))
      a <- f$fit$alpha[f$cs$component[j],,drop=FALSE]
      l <- ann[f$cs$lead_index[j],,drop=FALSE]
      untied <- !f$cs$lead_tied[j]
      stopifnot(all(abs(a %*% ann-expected_full[ii,,drop=FALSE])<1e-6),
                all(abs(sweep(expected_bg[ii,,drop=FALSE],2,colMeans(ann)))<1e-8),
                all(l[untied,]==expected_lead[ii[untied],]),
                all(is.na(expected_lead[ii[!untied],])))
      clean <- !ann[,"segmental_duplication"]
      row <- prev[ii]
      idx <- s$slider_row[row]
      if ("tested" %in% names(z)) stopifnot(all(z$tested[idx]==length(clean)))
      if ("clean" %in% names(z)) stopifnot(all(z$clean[idx]==sum(clean)))
      n_dup[row] <- vapply(f$cs$cs_number[j],
                           function(k) sum(!clean[f$fit$sets$cs[[k]]]),integer(1))
      mass[row] <- rowSums(a[,clean,drop=FALSE])
      use <- n_dup[row]==0 & s$n_dup[row]==0
      if (any(use)) {
        stopifnot(all(mass[row[use]]>0))
        retained <- ann[clean,tracks,drop=FALSE]
        for (k in tracks)
          stopifnot(all(abs(z[[paste0("bg_clean_",k)]][idx[use]]-mean(retained[,k]))<1e-8))
        full[row[use],] <- (a[use,clean,drop=FALSE] %*% retained)/mass[row[use]]
        lead[row[use & untied],] <- l[use & untied,tracks,drop=FALSE]
      }
      rm(f)
    }
    rm(baseline)
    if (h%%100L==0L) message("Low-purity additive genes ",h," / ",length(genes))
  }
  stopifnot(!anyNA(n_dup[prev]),all(is.finite(mass[prev])))
  list(n_dup=n_dup,mass=mass,full=full,lead=lead)
}

# Matrix columns are annotations. Full scores condition on all clean SNPs
# in the component, not just retained CS members. Lead annotations are
# unchanged for surviving sets. Background also uses only retained SNPs.
cs_scores <- function(z, s, archive, masked, previous=NULL) {
  tracks <- if (masked) cs_tracks[1:2] else cs_tracks
  pre <- if (masked) "clean_" else ""
  take <- function(prefix, ids) {
    vars <- paste0(prefix, tracks)
    a <- as.matrix(z[ids,..vars])
    colnames(a) <- tracks
    a
  }
  i <- s$slider_row
  j <- s$additive_row
  ok <- !masked | s$n_dup==0
  paired <- ok & !is.na(j) & (!masked | s$additive_n_dup==0)
  f <- take(pre,i)
  bg <- take(paste0("bg_",pre),i)
  lead <- take("lead_",i)
  add <- take(pre,j)
  add_lead <- take("lead_",j)
  valid <- function(m,good) all(is.finite(m[good,]) & m[good,]>=-1e-8 & m[good,]<=1+1e-6)
  stopifnot(valid(f,ok), valid(bg,ok), valid(lead,ok & !s$lead_tied),
            valid(add,paired), valid(add_lead,paired & !s$additive_lead_tied),
            all(abs(bg[paired,]-take(paste0("bg_",pre),j)[paired,])<1e-8))
  if (masked) {
    # Removing SNPs can only reduce the unnormalized annotated mass.
    clean <- which(z$n_dup==0)
    raw <- take("",clean)
    mass <- take(pre,clean)*z$mass_clean[clean]
    stopifnot(all(raw>=mass-1.1e-6), all(raw-mass<=z$segmental_duplication[clean]+1.1e-6))
  }
  result <- list(slider_vs_local=list(keep=ok, full=bg, lead=bg, tied=s$lead_tied),
                 slider_vs_matched_additive=list(keep=paired,full=add,lead=add_lead,
                                                  tied=s$lead_tied | s$additive_lead_tied))
  if (!masked) {
    # The original archive contains discarded low-purity additive components.
    prev <- s$low_purity_overlap & !is.na(s$old_additive_cs)
    old <- old_lead <- matrix(NA_real_,nrow(s),length(tracks),dimnames=list(NULL,tracks))
    for (k in tracks) {
      hp <- archive$hp[annotation==k & model=="slider"]
      q <- hp[s,on=cs_key,which=TRUE]
      stopifnot(!anyNA(q), all(abs(hp$full_A[q]-f[,k])<1e-6),
                all(abs(hp$background[q]-bg[,k])<1e-8))
      if (any(prev)) {
        a <- archive$original[annotation==k & model=="additive" & class=="shared"]
        idx <- a[s[prev,.(method,gene,tissue,cs=old_additive_cs)],on=cs_key,which=TRUE]
        stopifnot(!anyNA(idx),all(a$purity[idx]<=.5),all(a$pair[idx]==s$original_pair[prev]))
        old[prev,k] <- a$full_A[idx]
        old_lead[prev,k] <- a$lead_A[idx]
      }
    }
    stopifnot(valid(old,prev),valid(old_lead,prev & !s$old_additive_tied))
    result$slider_vs_low_purity_additive <- list(keep=prev, full=old, lead=old_lead,
                                                tied=s$lead_tied | s$old_additive_tied)
  } else if (!is.null(previous)) {
    prev <- ok & !is.na(previous$n_dup) & previous$n_dup==0L
    stopifnot(valid(previous$full,prev),valid(previous$lead,prev & !s$old_additive_tied))
    result$slider_vs_low_purity_additive <- list(keep=prev, full=previous$full, lead=previous$lead,
                                                tied=s$lead_tied | s$old_additive_tied)
  }
  list(full=f, lead=lead, comparisons=result)
}

cs_bands <- function(x, breaks) {
  lo <- c(0, breaks)
  labels <- paste0("[",sprintf("%.2f",lo),",",c(sprintf("%.2f)",breaks),"1.00]"))
  labels[1L+findInterval(x,breaks)]
}

# Scores are percentages of posterior mass or fractions of untied leads.
# A group's estimate is its mean within-unit difference in percentage
# points. Cluster on the archived 1-Mb TSS block across genes and tissues.
cs_stat <- function(i, meta, score, reference, tied) {
  take <- i[!tied[i]]
  n <- length(take)
  k <- ncol(score)
  y <- score[take,,drop=FALSE]
  y0 <- reference[take,,drop=FALSE]
  stopifnot(all(is.finite(y)),all(is.finite(y0)))
  dx <- 100*(y-y0)
  avg <- function(a) if (n) colMeans(a) else rep(NA_real_,k)
  est <- avg(dx)
  if (n) {
    infl <- rowsum(sweep(dx,2,est), meta$locus[take], reorder=FALSE)/n
  } else infl <- matrix(numeric(0),0,k)
  list(eligible=length(i),excluded_ties=length(i)-n,sets=n,
       genes=uniqueN(meta$gene[take]), regions=uniqueN(meta$region[take]),
       tissues=uniqueN(meta$tissue[take]), blocks=nrow(infl),
       mean_slider=avg(y),mean_baseline=avg(y0),estimate_pp=est,
       annotation=colnames(score),influence=infl)
}

cs_interval <- function(stat, ref=NULL) {
  a <- stat$influence
  est <- stat$estimate_pp
  ok <- stat$blocks>=2L
  if (!is.null(ref)) {
    # Common blocks enter once, with opposite signs for the two groups.
    # This also handles overlapping groups correctly.
    blocks <- c(rownames(a),rownames(ref$influence))
    a <- rbind(a,-ref$influence)
    if (length(blocks)) a <- rowsum(a,blocks,reorder=FALSE)
    est <- est-ref$estimate_pp
    ok <- ok && ref$blocks>=2L
  }
  b <- nrow(a)
  se <- if (ok) sqrt(b/(b-1)*colSums(a^2)) else rep(NA_real_,length(est))
  list(joint_blocks=b,estimate_pp=est,se_pp=se,low95_pp=est-1.96*se,high95_pp=est+1.96*se)
}

cs_groups <- function(d) {
  result <- list(all=list(type="all",group="all",cutoff=NA_real_,keep=rep(TRUE,nrow(d))))
  for (t in cs_thresholds) {
    call <- d$cs_lfsr<t
    stopifnot(!any(call & d$direction=="tie"))
    groups <- list(low=call, positive=call & d$direction=="positive",
                   negative=call & d$direction=="negative",other=!call)
    for (g in names(groups)) {
      tag <- paste(g,t,sep="_")
      result[[tag]] <- list(type="lfsr",group=g,cutoff=t,keep=groups[[g]])
    }
  }
  bins <- list(lfsr_bin=cs_bands(d$cs_lfsr,cs_thresholds))
  if ("cs_delta_mean" %in% names(d))
    bins$abs_mean_delta_bin <- cs_bands(abs(d$cs_delta_mean), c(.05,.1,.2,.35,.5))
  for (type in names(bins)) {
    for (g in sort(unique(bins[[type]]))) {
      result[[paste(type,g)]] <- list(type=type,group=g,cutoff=NA_real_,keep=bins[[type]]==g)
    }
  }
  result
}

cs_populations <- function(d, comparison, keep) {
  select <- list(all=keep)
  if (comparison=="slider_vs_low_purity_additive") {
    select$low_purity_only_region <- keep & d$class=="new"
    return(select)
  }
  select$other_23_tissues <- keep & !d$tissue %chin% c("Vagina","Uterus","Ovary","Prostate")
  if (comparison=="slider_vs_local") {
    for (kind in unique(d$paper_class)) select[[kind]] <- keep & d$paper_class==kind
    select$low_purity_overlap <- keep & d$low_purity_overlap
    select$low_purity_only_region <- keep & d$low_purity_overlap & d$class=="new"
  } else {
    for (kind in c("changed_lead","same_lead","tied_lead"))
      select[[kind]] <- keep & d$lead_group==kind
  }
  select
}

# A small cache of group estimates allows both direct within-stratum
# comparisons and contrasts across CS classes or changed/unchanged leads.
cs_pool <- function(d, values, masked, method_name, comparison, kind, groups) {
  ref <- values$comparisons[[comparison]]
  keep <- ref$keep & d$method==method_name
  if (!any(keep)) return(NULL)
  tied <- if (kind=="lead") ref$tied else rep(FALSE,nrow(d))
  stopifnot(!anyNA(tied[keep]))
  populations <- cs_populations(d,comparison,keep)
  head <- list(method=method_name,mask=if (masked) "no_segdup" else "all",
               comparison=comparison,score=kind)
  describe <- function(idx) cs_stat(idx,d,values[[kind]],ref[[kind]],tied)
  info <- function(x) x[setdiff(names(x),c("estimate_pp","influence"))]
  cache <- list()
  estimates <- list()
  contrasts <- list()
  for (scope in names(populations)) {
    eligible <- populations[[scope]]
    if (!any(eligible)) next
    for (tag in names(groups)) {
      g <- groups[[tag]]
      i <- which(eligible & g$keep)
      if (!length(i)) next
      x <- describe(i)
      cache[[scope]][[tag]] <- x
      estimates[[length(estimates)+1L]] <- c(head,list(subset=scope, stratification=g$type,
        cutoff=g$cutoff,group=g$group),info(x),cs_interval(x))
    }
  }
  contrast <- function(scope, tag, ref_scope, ref_tag) {
    x <- cache[[scope]][[tag]]
    y <- cache[[ref_scope]][[ref_tag]]
    if (is.null(x) || is.null(y)) return(NULL)
    group <- groups[[tag]]
    numer <- info(x)
    denom <- info(y)
    denom$annotation <- NULL
    names(denom) <- paste0("ref_",names(denom))
    c(head,list(subset=scope, stratification=group$type,cutoff=group$cutoff,
                group=group$group,ref_subset=ref_scope,ref_group=groups[[ref_tag]]$group),
      numer,denom,list(group_pp=x$estimate_pp, ref_group_pp=y$estimate_pp),cs_interval(x,y))
  }
  for (scope in names(cache)) {
    for (t in cs_thresholds) {
      for (pair in list(c("low","other"),c("positive","other"),
                        c("negative","other"),c("positive","negative"))) {
        id <- paste(pair,t,sep="_")
        contrasts[[length(contrasts)+1L]] <- contrast(scope,id[1],scope,id[2])
      }
    }
  }
  for (pair in list(c("changed_lead","same_lead"),c("additional","shared"),
                    c("new","shared"),c("low_purity_overlap","shared"))) {
    tags <- intersect(names(cache[[pair[1]]]),names(cache[[pair[2]]]))
    for (tag in tags)
      contrasts[[length(contrasts)+1L]] <- contrast(pair[1],tag,pair[2],tag)
  }
  # Tissue-specific summaries use the whole population of each comparison.
  # Do not split again by CS class or discovery status within small tissues.
  tissue <- list()
  for (tag in names(groups)) {
    g <- groups[[tag]]
    if (!g$type %in% c("all","lfsr")) next
    idx <- which(keep & g$keep)
    blocks <- split(idx,d$tissue[idx])
    for (t in names(blocks)) {
      x <- describe(blocks[[t]])
      tissue[[length(tissue)+1L]] <- c(head,list(tissue=t,stratification=g$type,
        cutoff=g$cutoff,group=g$group),info(x),cs_interval(x))
    }
  }
  list(estimates=rbindlist(estimates),contrasts=rbindlist(contrasts),by_tissue=rbindlist(tissue))
}

cs_stratified <- function(sets, delta, run, out, low_mask=FALSE) {
  z <- cs_read_sets(sets)
  arc <- cs_archive(run)
  meta <- cs_metadata(z,delta,arc)
  previous <- if (low_mask) cs_previous_mask(meta,z,arc,run)
  if (!is.null(previous))
    meta[,':='(old_additive_n_dup=previous$n_dup,old_additive_mass_clean=previous$mass)]
  groups <- cs_groups(meta)
  summaries <- list()
  for (masked in c(FALSE, TRUE)) {
    scores <- cs_scores(z,meta,arc,masked,previous)
    for (m in cs_priors) {
      for (comp in names(scores$comparisons)) for (kind in c("full","lead")) {
        a <- cs_pool(meta,scores,masked,m,comp,kind,groups)
        if (length(a)) summaries[[length(summaries)+1L]] <- a
      }
    }
  }
  stopifnot(length(summaries)>0L)
  tables <- lapply(c("estimates","contrasts","by_tissue"),function(name)
    rbindlist(lapply(summaries, "[[", name),use.names=TRUE,fill=TRUE))
  names(tables) <- c("estimates","contrasts","by_tissue")
  tables$membership <- meta[,!c("model","annotation","full_A","background","lead_A",
                                "region","slider_row","additive_row"),with=FALSE]
  dir.create(out, recursive=TRUE, showWarnings=FALSE)
  paths <- file.path(out,paste0("cs_",names(tables),".csv"))
  if (any(file.exists(paths))) stop("Choose a fresh location for CS summaries")
  for (j in seq_along(paths)) fwrite(tables[[j]], paths[j], na="NA")
  invisible(tables)
}
