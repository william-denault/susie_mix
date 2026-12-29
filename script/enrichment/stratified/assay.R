# Source after library(data.table) and mix18/mpra.R. The data frames supplied
# to sx_mpra are cs_stratified(...)$membership, sx_members(...), and the
# matched four-model mpra_background.csv. mpra is the e18_mpra_reader closure.
#
# Count each measured CS once. Its score is the hit fraction among assayed
# members (or the binary result for an untied lead). Keep unmeasured sets
# in the coverage denominator only. The reference is the fraction among
# unique assayed variants tested in the same tissue with the same mask.
# A SNP shared by two CSs can contribute to each. Report distinct SNP
# counts as well as occurrences. No independence across sets is assumed.

sx_assay_counts <- function(meta, rows, ids, assay, kind) {
  # Map the selected tissue's members to the tissue's CS indices. In lead
  # mode exclude ties even if the arbitrary first lead was assayed.
  k <- match(rows$i,ids)
  snp <- match(rows$snp,rownames(assay))
  n <- length(ids)
  stopifnot(!anyNA(k),!anyNA(snp))
  if (kind=="lead") {
    keep <- which(!meta$lead_tied[rows$i] & rows$snp==meta$lead_snp[rows$i])
    k <- k[keep]
    snp <- snp[keep]
    stopifnot(all(tabulate(k,n)==as.integer(!meta$lead_tied[ids])))
  }
  tested <- tabulate(k,n)
  measured <- !is.na(assay[snp,1])
  k <- k[measured]
  snp <- snp[measured]
  hit <- vapply(1:2,function(j) tabulate(k[assay[snp,j]==1],n),integer(n))
  list(tested=tested,measured=tabulate(k,n),hits=matrix(hit,n,2L),
       variants=split(snp,factor(k,levels=seq_len(n))))
}

sx_assay_summary <- function(i, d, score, assay, ref) {
  eligible <- i[score$tested[i]>0L]
  measured <- i[score$measured[i]>0L]
  n <- length(measured)
  y <- score$hits[measured,,drop=FALSE]
  observed <- if (n) colMeans(y/score$measured[measured]) else rep(NA_real_,2L)
  variants <- unique(as.integer(unlist(score$variants[measured],use.names=FALSE)))
  hits <- colSums(assay[variants,,drop=FALSE])
  stopifnot(all(hits<=ref$hits),
            all(length(variants)-hits<=ref$measured_variants-ref$hits))
  list(eligible=length(i),excluded_ties=length(i)-length(eligible),
       sets=length(eligible),assayed_sets=n,unassayed_sets=length(eligible)-n,
       pct_assayed_sets=if (length(eligible)) 100*n/length(eligible) else NA_real_,
       assayed_genes=uniqueN(d$gene[measured]),assayed_blocks=uniqueN(d$locus[measured]),
       tested_occurrences=sum(score$tested[i]),assayed_occurrences=sum(score$measured[i]),
       hit_occurrences=colSums(y),hit_sets=colSums(y>0L),
       assayed_unique_snps=length(variants),unique_hits=unname(hits),
       fraction=observed,background_measured=ref$measured_variants,
       background_hits=ref$hits,background=ref$background,
       estimate_pp=100*(observed-ref$background),
       fold=ifelse(ref$background>0,observed/ref$background,NA_real_))
}

sx_mpra <- function(meta, members, mpra, baseline) {
  # Only the two matched cell line / tissue pairs are interpretable.
  meta <- as.data.table(meta)
  members <- as.data.table(members)
  baseline <- as.data.table(baseline)
  tissues <- intersect(names(e18_mpra_types),unique(meta$tissue))
  stopifnot(length(tissues)>0L,!anyDuplicated(baseline,by=c("tissue","annotation","mask")),
            !anyDuplicated(meta,by=c("method","gene","tissue","cs")),
            all(meta$method %chin% c("npmle","unimodal")), !anyNA(meta$lead_tied),
            all(meta$n_dup>=0),all(meta$cs_lfsr %between% c(0,1+1e-8)),
            all(meta$direction[meta$cs_lfsr<.10] %chin% c("positive","negative")),
            !anyNA(meta$paper_class), !anyNA(meta$locus))
  rows <- members[tissue %chin% tissues]
  stopifnot(all(rows$i %between% c(1L,nrow(meta))),
            all(rows$gene==meta$gene[rows$i]),all(rows$method==meta$method[rows$i]),
            all(rows$tissue==meta$tissue[rows$i]),!anyDuplicated(rows,by=c("i","snp")))
  out <- list()
  for (t in tissues) {
    ids <- which(meta$tissue==t)
    d <- meta[ids]
    r <- rows[tissue==t]
    sizes <- tabulate(match(r$i,ids),length(ids))
    stopifnot(all(sizes>0L),all(d$n_dup<=sizes))
    if ("n_snps" %in% names(d)) stopifnot(all(sizes==d$n_snps))
    variants <- unique(r$snp)
    a <- mpra(variants,t)
    stopifnot(identical(rownames(a),variants),identical(colnames(a),e18_mpra_tracks(t)),
              all(is.na(a) | a %in% 0:1),identical(is.na(a[,1]),is.na(a[,2])),
              all(a[,1]<=a[,2],na.rm=TRUE))
    scores <- list(lead=sx_assay_counts(meta,r,ids,a,"lead"),
                   member=sx_assay_counts(meta,r,ids,a,"member"))
    for (scope in c("all","no_segdup")) {
      ref <- baseline[tissue==t & mask==scope]
      ref <- ref[match(colnames(a),annotation)]
      stopifnot(identical(ref$annotation,colnames(a)),
                all(ref$measured_variants>=ref$hits & ref$hits>=0),
                ref$measured_variants[1]==ref$measured_variants[2],ref$hits[1]<=ref$hits[2],
                all(is.na(ref$background)==(ref$measured_variants==0)),
                all(abs(ref$background-ref$hits/ref$measured_variants)<1e-8,na.rm=TRUE))
      clean <- scope=="all" | d$n_dup==0L
      for (m in unique(d$method)) for (s in c("all",sort(unique(d$paper_class)))) {
        idx <- which(clean & d$method==m & (s=="all" | d$paper_class==s))
        for (cut in c(NA_real_,.01,.05,.10)) {
          # Preserve rows with zero assayed sets and their actual denominators.
          groups <- list(all=idx)
          if (!is.na(cut)) {
            low <- d$cs_lfsr[idx]<cut
            called <- idx[low]
            groups <- list(called=called,other=idx[!low],
                           positive=called[d$direction[called]=="positive"],
                           negative=called[d$direction[called]=="negative"])
          }
          for (g in names(groups)) for (kind in names(scores)) {
            tag <- list(method=m,tissue=t,mask=scope,track=colnames(a),estimand=kind,
                        cutoff=cut,group=g,stratum=s)
            stat <- sx_assay_summary(groups[[g]],d,scores[[kind]],a,ref)
            out[[length(out)+1L]] <- c(tag,stat)
          }
        }
      }
    }
  }
  rbindlist(out)
}
