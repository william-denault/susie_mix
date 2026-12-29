# Read-only, no refit. Source script/enrichment/mix18/slider_reader.R first.
# At the project root create ctx <- td_context() once per worker. For each
# gene, td_gene(ctx, rows) returns one SNP data.frame per row of changed.csv
# in exactly that order. Keep each gene only until scoring is complete.
# Requires data.table. The optional cohort=TRUE mode also needs the original
# GTEx PLINK files, 24 GiB Slurm allocation and SCAN_* memory variables.

td_bed <- function(path, md5) {
  stopifnot(identical(unname(tools::md5sum(path)),md5))
  x <- data.table::fread(file=path,header=FALSE,data.table=FALSE,
                         col.names=c("chr","start","end"))
  stopifnot(nrow(x)>0L,!anyNA(x),all(x$start>=0 & x$end>x$start))
  lapply(split(seq_len(nrow(x)),x$chr),function(i)
    list(start=sort(x$start[i]),end=sort(x$end[i])))
}

td_contains <- function(track,chr,bp) {
  stopifnot(length(chr)==1L,!is.na(chr),all(is.finite(bp)),all(bp>=1))
  z <- track[[chr]]
  if (is.null(z)) return(rep(FALSE,length(bp)))
  # Count active half-open BED intervals at 0-based SNP coordinates.
  findInterval(bp-1,z$start)>findInterval(bp-1,z$end)
}

td_context <- function(cohort=FALSE, root=".") {
  stopifnot(is.logical(cohort),length(cohort)==1L,!is.na(cohort))
  base <- file.path(root,"slider_fit_npmle_unimod")
  bed <- file.path(root,"output/slider_followup_inputs/ucsc_hg38")
  ctx <- e18_slider_context(file.path(base,"current"))
  ctx$results <- file.path(root,"results")
  ctx$dup <- td_bed(file.path(bed,"genomicSuperDups.bed"),"c16b6d45ed03660fab7751e3f7a6e994")
  ctx$pooled <- td_bed(file.path(bed,"wgEncodeRegDnaseClustered.bed"),"c59b73627de0258e03dd5eb46bcea655")
  if (cohort) {
    m <- readRDS(file.path(ctx$home,"manifest.rds"))
    code <- c("scan/scan_core.R","scan/fit_helpers.R")
    paths <- file.path(base,"runtime",code)
    stopifnot(all(code %in% names(m$code)),all(unname(tools::md5sum(paths))==unname(m$code[code])))
    env <- new.env(parent=baseenv())
    # ia_qc uses the standard stats implementation of pchisq.
    env$pchisq <- stats::pchisq
    env$tail <- utils::tail
    for (f in paths) sys.source(f,envir=env)
    ctx$extract <- env$em_extract
    ctx$ready <- m$ready
    ctx$settings <- m$settings
    ctx$meta <- as.data.frame(m$genes)
  }
  ctx
}

td_global_maf <- function(ctx,idx) {
  if (is.null(ctx$extract)) return(NULL)
  X <- ctx$extract(ctx$meta[idx,,drop=FALSE],ctx$ready,ctx$settings,tempdir())$X
  stopifnot(nrow(X)==866L,!anyDuplicated(rownames(X)),!anyNA(X))
  freq <- colMeans(X)/2
  stopifnot(all(freq>0 & freq<1))
  setNames(pmin(freq,1-freq),e18_slider_names(colnames(X)))
}

td_reduce <- function(f,snps,ids,status) {
  ans <- e18_slider_reduce(f,snps,ids,status)
  counts <- f$genotype_counts[,as.character(0:2),drop=FALSE]
  stopifnot(is.matrix(counts),nrow(counts)==length(snps),
            all(is.finite(counts)),all(counts>=0),all(counts==floor(counts)),
            all(rowSums(counts)==length(ids)))
  freq <- (counts[,2]+2*counts[,3])/(2*length(ids))
  stopifnot(all(freq>0 & freq<1))
  ans$maf <- setNames(pmin(freq,1-freq),e18_slider_names(snps))
  ans
}

td_read_slider <- function(ctx,gene,method) {
  # Reuse the original reader and all its receipt and reuse checks. The
  # private copy retains folded frequencies before releasing the large fit.
  reader <- e18_slider_gene
  environment(reader) <- list2env(list(e18_slider_reduce=td_reduce),parent=environment(reader))
  reader(ctx,gene,method)
}

td_additive <- function(z) {
  f <- z$susie_add
  ids <- colnames(f$alpha)
  map <- z$add_predictor_map
  if (!is.null(map)) {
    k <- match(seq_len(ncol(f$alpha)),map$predictor_index)
    stopifnot(!anyNA(k),length(k)==nrow(map),!anyDuplicated(map$predictor_index))
    if (!is.null(ids) && !is.null(map$predictor_name))
      stopifnot(identical(ids,as.character(map$predictor_name[k])))
    ids <- as.character(map$snp[k])
  }
  stopifnot(length(ids)>0L,!anyDuplicated(ids),!anyNA(ids),!any(f$null_index>0))
  red <- e18_slider_reduce(f,ids,NULL,"ok")
  rownames(red$alpha) <- red$cs_summary$cs
  red$n <- if(length(z$n_ind)) z$n_ind else z$n
  if (!length(red$n)) red$n <- length(z$sample_ids)
  stopifnot(length(red$n)==1L,red$n>0)
  red$ids <- z$sample_ids
  red
}

td_tss <- function(r) {
  # Two different leads and their absolute distances identify a unique
  # TSS. Keep the original missing_annotation rows missing for adjustment.
  x <- as.numeric(c(r$additive_dist,r$slider_dist))
  if (all(is.na(x))) return(NA_real_)
  p <- as.numeric(sub("^[^_]+_([0-9]+)_.*$","\\1",c(r$additive_lead,r$slider_lead)))
  stopifnot(length(x)==2L,all(is.finite(x)),all(x>=0),p[1]!=p[2])
  tss <- intersect(p[1]+c(-1,1)*x[1],p[2]+c(-1,1)*x[2])
  stopifnot(length(tss)==1L,tss>0)
  tss
}

td_pair <- function(ctx,idx,r,a,z,global=NULL) {
  # One row per SNP in the complete component, not just a CS member.
  b <- e18_slider_pair(z,a$snps,a$n,a$ids)
  stopifnot(identical(b$status,"ok"))
  ga <- ctx$genes[idx,,drop=FALSE]
  stopifnot(ga$gene==r$gene,ga$locus==r$locus)
  snps <- a$snps
  canon <- e18_slider_names(snps)
  chr <- paste0("chr",ga$chromosome)
  bp <- as.numeric(sub("^[^_]+_([0-9]+)_.*$","\\1",canon))
  stopifnot(all(startsWith(canon,paste0(chr,"_"))),all(is.finite(bp)))
  tss <- td_tss(r)
  fitted <- unname(z$maf[canon])
  maf <- if(is.null(global)) fitted else unname(global[canon])
  stopifnot(length(fitted)==length(snps),all(is.finite(fitted)),all(fitted>0 & fitted<=.5),
            length(maf)==length(snps),all(is.finite(maf)),all(maf>0 & maf<=.5))
  x <- data.frame(snp=snps,chr=chr,bp=bp,tss=tss,dist=abs(bp-tss),
                  scan_tss=ga$tss,scan_dist=abs(bp-ga$tss),maf=maf,maf_fitted=fitted,
                  dup=td_contains(ctx$dup,chr,bp),pooled=td_contains(ctx$pooled,chr,bp))
  for (name in c("additive","slider")) {
    getval <- function(key) r[[paste0(name,"_",key)]]
    f <- if (name=="additive") a else b
    j <- match(getval("cs"),f$cs_summary$cs)
    info <- f$cs_summary[j,,drop=FALSE]
    members <- if (name=="additive") f$cs[[j]] else f$sets$cs[[j]]
    alpha <- as.numeric(f$alpha[j,])
    lead <- which.max(alpha)
    stopifnot(!is.na(j),!info$lead_tied,info$purity>.5,
              abs(info$purity-getval("purity"))<1e-7,
              length(members)==getval("size"),sum(x$dup[members])==getval("n_dup"),
              length(alpha)==nrow(x),abs(sum(alpha)-1)<1e-6,
              snps[lead]==getval("lead"),lead %in% members,
              x$pooled[lead]==as.logical(getval("peak")),
              abs(sum(alpha[x$pooled])-getval("full_A"))<1e-6)
    x[[name]] <- alpha
    x[[paste0(name,"_lead")]] <- seq_along(snps)==lead
    x[[paste0(name,"_cs")]] <- seq_along(snps) %in% members
  }
  stopifnot(sum(x$additive_cs & x$slider_cs)==r$n_intersection,
            sum(x$additive_cs | x$slider_cs)==r$n_union,
            !any(x$additive_lead & x$slider_lead),
            as.logical(r$clean)==!any(x$dup & (x$additive_cs | x$slider_cs)))
  x
}

td_gene <- function(ctx,rows) {
  rows <- as.data.frame(rows,stringsAsFactors=FALSE)
  gene <- unique(rows$gene)
  idx <- match(gene,ctx$genes$gene)
  stopifnot(length(gene)==1L,!is.na(idx),grepl("^[A-Za-z0-9_.-]+$",gene),
            all(rows$method %in% c("npmle","unimodal")),
            all(rows$tissue %in% ctx$tissues))
  global <- td_global_maf(ctx,idx)
  baseline <- readRDS(file.path(ctx$results,paste0(gene,".rds")))
  needed <- unique(rows$tissue)
  a <- setNames(lapply(needed,function(t) td_additive(baseline[[t]])),needed)
  rm(baseline)
  answers <- vector("list",nrow(rows))
  for (m in unique(rows$method)) {
    z <- td_read_slider(ctx,gene,m)
    for (i in which(rows$method==m)) {
      t <- rows$tissue[i]
      answers[[i]] <- td_pair(ctx,idx,rows[i,,drop=FALSE],a[[t]],z[[t]],global)
    }
    rm(z)
  }
  answers
}
