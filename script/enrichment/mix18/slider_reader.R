# Standalone read-only access to the indexed RCC fixed-prior checkpoints.
# Mirrors fu_prepare/fu_gene, sem_snps/sem_pip/sem_cs and ff_region. Keep
# the saved PIPs and native sets, including capped fits, without refitting.
e18_slider_context <- function(home="slider_fit_npmle_unimod/current") {
  sources <- file.path(home,c("manifest.rds","SCAN_COMPLETE.rds"))
  m <- readRDS(sources[1])
  gate <- readRDS(sources[2])
  g <- as.data.frame(m$genes)
  t <- m$tissues
  methods <- c("npmle","unimodal")
  stopifnot(isTRUE(gate$complete),is.character(m$run_id),length(m$run_id)==1L,
            !is.na(m$run_id),nzchar(m$run_id),identical(gate$run_id,m$run_id),
            isTRUE(gate$n_genes==nrow(g)),isTRUE(gate$n_tissues==length(t)),
            is.character(t),length(t)>0,!anyNA(t),!anyDuplicated(t),all(nzchar(t)),
            nrow(g)>0L,all(c("index","gene","chromosome","tss") %in% names(g)),
            !anyNA(g$gene),all(nzchar(g$gene)),!anyDuplicated(g$gene),
            !anyDuplicated(g$index),setequal(g$index,seq_len(nrow(g))),
            all(is.finite(g$tss) & g$tss>0))
  g$chromosome <- sub("^chr","",g$chromosome)
  stopifnot(all(g$chromosome %in% c(1:22,"X","Y")))
  g$locus <- paste0("chr",g$chromosome,"_",(g$tss-1)%/%1000000)
  cols <- sprintf("w_%02d",1:17)
  priors <- setNames(lapply(methods,function(k) {
    p <- as.data.frame(m$priors[[k]])
    stopifnot(setequal(t,p$tissue),!anyDuplicated(p$tissue),all(cols %in% names(p)))
    a <- as.matrix(p[match(t,p$tissue),cols,drop=FALSE])
    stopifnot(is.numeric(a),all(is.finite(a)),all(a>=0),all(abs(rowSums(a)-1)<1e-8))
    rownames(a) <- t
    a
  }),methods)
  list(home=home,run_id=m$run_id,genes=g,tissues=t,priors=priors,sources=sources)
}

e18_slider_names <- function(ids) {
  # Strip an optional PLINK counted allele only if it is REF or ALT.
  # Chromosome, location, ordered REF/ALT and genome build stay intact.
  pattern <- paste0("^(?:chr)?((?:[1-9]|1[0-9]|2[0-2]|X|Y|MT?)_[1-9][0-9]*_",
                    "([ACGT]+)_(?!\\2_)([ACGT]+)_b38)(?:_(?:\\2|\\3))?$")
  if (anyNA(ids) || !all(grepl(pattern,ids,perl=TRUE)))
    stop("Invalid GTEx GRCh38 SNP identifier.")
  ids <- sub(pattern,"chr\\1",ids,perl=TRUE)
  if (anyDuplicated(ids)) stop("More than one predictor per biological SNP.")
  ids
}

e18_slider_gene <- function(ctx,gene,method) {
  stopifnot(length(method)==1L,method %in% c("npmle","unimodal"),
            length(gene)==1L,!is.na(gene),nzchar(gene))
  at <- match(gene,ctx$genes$gene)
  if (is.na(at)) return(NULL)
  idx <- ctx$genes$index[at]
  file <- sprintf("gene_%06d.rds",idx)
  path <- file.path(ctx$home,method,"iteration_001","results",file)
  receipt <- readRDS(file.path(ctx$home,method,"receipts",file))
  info <- file.info(path)
  stopifnot(isTRUE(receipt$complete),identical(receipt$run_id,ctx$run_id),
            identical(receipt$method,method),isTRUE(receipt$index==idx),
            isTRUE(receipt$gene==gene),isTRUE(info$size==receipt$size),
            isTRUE(as.numeric(info$mtime)==receipt$mtime))
  z <- readRDS(path)
  # Reused fits deliberately retain the prior run ID. The active receipt
  # identifies that source and the audit records the original status.
  audit <- as.data.frame(receipt$audit)
  stopifnot(isTRUE(z$complete),is.null(z[["error"]]),isTRUE(z$iteration==1L),
            isTRUE(z$gene==gene),isTRUE(z$index==idx),identical(z$method,method),
            !anyDuplicated(names(z$tissues)),setequal(names(z$tissues),ctx$tissues),
            all(c("index","gene","method","tissue","status","source_run_id","n","n_snps") %in% names(audit)),
            !anyDuplicated(audit$tissue),setequal(audit$tissue,ctx$tissues),
            all(audit$index==idx),all(audit$gene==gene),all(audit$method==method),
            length(z$run_id)==1L,all(audit$source_run_id==z$run_id))
  # The audit above identifies the original run for every tissue, even for
  # historical receipts without the extra nested reuse metadata.
  source <- receipt[["reused_from"]][["run_id"]]
  if (length(source) && !identical(z$run_id,source))
    stop("Wrong source run for ",path)
  allowed <- c("too_few_samples","zero_phenotype_variance","no_snps_after_global_qc",
               "no_snps_after_tissue_qc","expression_missing","annotation_missing",
               "ambiguous_recovery_annotation")
  # Do not retain alpha_delta or whole fitted objects between genes or priors.
  # The much smaller retained alpha rows suffice for component scores.
  out <- setNames(vector("list",length(ctx$tissues)),ctx$tissues)
  for (tissue in ctx$tissues) {
    v <- z$tissues[[tissue]]
    f <- v[["fit_slide_prior"]]
    row <- match(tissue,audit$tissue)
    stopifnot(isTRUE(v$status==audit$status[row]))
    if (!v$status %in% c("ok","iteration_cap")) {
      stopifnot(is.null(f),v$status %in% allowed)
      out[[tissue]] <- list(status=v$status)
      next
    }
    ids <- as.character(v$sample_ids)
    snps <- as.character(v$snps)
    stopifnot(isTRUE(v$n==audit$n[row]),isTRUE(v$n_snps==audit$n_snps[row]),
              length(ids)==v$n,length(ids)>0L,!anyNA(ids),all(nzchar(ids)),!anyDuplicated(ids),
              length(snps)==v$n_snps,length(snps)>0L,!anyNA(snps),all(nzchar(snps)),!anyDuplicated(snps),
              identical(colnames(f$alpha),snps),!any(f$null_index>0),
              isTRUE(all.equal(as.numeric(f$delta_grid),seq(-1,1,length.out=17),tolerance=1e-12)),
              isTRUE(all.equal(as.numeric(f$delta_prior),as.numeric(ctx$priors[[method]][tissue,]),tolerance=1e-10)))
    out[[tissue]] <- e18_slider_reduce(f,snps,ids,v$status)
  }
  out
}

e18_slider_reduce <- function(f,snps,ids,status) {
  a <- f$alpha
  p <- as.numeric(f$pip)
  s <- f$sets
  stopifnot(is.matrix(a),nrow(a)>0L,ncol(a)==length(snps),is.numeric(a),all(is.finite(a)),
            all(a>=0 & a<=1+1e-8),all(abs(rowSums(a)-1)<=1e-6),length(p)==length(snps),
            all(is.finite(p)),all(p>=0 & p<=1),"cs" %in% names(s))
  n <- length(s$cs)
  ell <- integer()
  cs <- list()
  pu <- numeric()
  labs <- character()
  if (n) {
    ell <- s$cs_index
    stopifnot(length(ell)==n,all(is.finite(ell)),all(ell==floor(ell) & ell>=1 & ell<=nrow(a)),
              !anyDuplicated(ell),"min.abs.corr" %in% colnames(s$purity))
    labs <- names(s$cs)
    if (is.null(labs)) labs <- paste0("L",ell)
    stopifnot(!anyNA(labs),all(nzchar(labs)),!anyDuplicated(labs))
    # Named purity rows take precedence over the physical table order, just
    # as in sem_cs. The positional fallback requires one row per set.
    rows <- match(labs,rownames(s$purity))
    if (anyNA(rows)) {
      stopifnot(nrow(s$purity)==n)
      rows <- seq_len(n)
    }
    pu <- as.numeric(s$purity[rows,"min.abs.corr"])
    stopifnot(all(is.finite(pu)),all(pu>=0 & pu<=1+1e-8))
    good <- which(pu>.5)
    ell <- as.integer(ell[good])
    labs <- labs[good]
    pu <- pu[good]
    cs <- lapply(s$cs[good],function(j) {
      stopifnot(is.numeric(j),length(j)>0L,!anyDuplicated(j),all(is.finite(j)),
                all(j==floor(j) & j>=1L & j<=length(snps)))
      as.integer(j)
    })
    names(cs) <- labs
  }
  q <- a[ell,,drop=FALSE]
  lead <- vapply(seq_along(cs),function(i) {
    members <- cs[[i]]
    members[which.max(q[i,members])]
  },integer(1))
  tied <- vapply(seq_along(cs),function(i) sum(q[i,]==q[i,lead[i]])>1L,logical(1))
  mass <- vapply(seq_along(cs),function(i) sum(q[i,cs[[i]]]),numeric(1))
  tab <- data.frame(cs=labs,component=ell,purity=pu,retained=rep(TRUE,length(cs)),
                    n_snps=unname(lengths(cs)),lead=snps[lead],lead_pip=p[lead],
                    lead_tied=tied,alpha=mass,stringsAsFactors=FALSE)
  list(status="ok",fit_status=status,sample_ids=ids,snps=snps,pip=p,alpha=q,cs=cs,
       lead_index=lead,cs_summary=tab)
}

e18_slider_pair <- function(x,snps,n_ind,sample_ids=NULL) {
  if (is.null(x)) return(list(status="missing_tissue"))
  if (!identical(x$status,"ok")) return(list(status=x$status))
  if (!isTRUE(length(x$sample_ids)==n_ind)) return(list(status="sample_mismatch"))
  check <- "counts_match_ids_unavailable"
  if (length(sample_ids)) {
    if (!identical(as.character(sample_ids),x$sample_ids)) return(list(status="sample_mismatch"))
    check <- "ids_match"
  }
  snps <- as.character(snps)
  if (length(snps)!=length(x$snps)) return(list(status="snp_mismatch"))
  canonical <- e18_slider_names(snps)
  orig <- if (identical(snps,x$snps)) canonical else e18_slider_names(x$snps)
  order <- match(canonical,orig)
  if (anyNA(order)) return(list(status="snp_mismatch"))
  inverse <- integer(length(order))
  inverse[order] <- seq_along(order)
  tab <- x$cs_summary
  tab$lead <- snps[inverse[x$lead_index]]
  a <- x$alpha[,order,drop=FALSE]
  dimnames(a) <- list(tab$cs,snps)
  cs <- setNames(lapply(x$cs,function(j) inverse[j]),tab$cs)
  sets <- list(cs=cs,cs_index=tab$component,coverage=tab$alpha,
               purity=data.frame(min.abs.corr=tab$purity,row.names=tab$cs))
  list(status="ok",fit_status=x$fit_status,sample_check=check,pip=setNames(x$pip[order],snps),
       alpha=a,sets=sets,cs_summary=tab)
}
