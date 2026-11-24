read_l1_likelihoods <- function(results,tissue,p_cutoff=NULL) {
  index <- read.csv(file.path(results,"tissue_index.csv"),stringsAsFactors=FALSE)
  hit <- which(index$tissue==tissue)
  if(length(hit)!=1L)stop("Tissue not found in tissue_index.csv")
  x <- readRDS(file.path(results,index$rds[hit]))
  if(!identical(x$tissue,tissue))stop("Wrong tissue matrix")
  filter_l1_likelihoods(x,p_cutoff)
}
filter_l1_likelihoods <- function(x,p_cutoff=NULL) {
  if(ncol(x$log_L)!=17L||nrow(x$log_L)!=nrow(x$row_metadata)||
     !identical(rownames(x$log_L),x$row_metadata$row_id)||
     !identical(dim(x$log_L),dim(x$log_BF)))stop("Matrix/metadata mismatch")
  keep <- rep(TRUE,nrow(x$log_L))
  if(!is.null(p_cutoff)) {
    if(length(p_cutoff)!=1L||!is.finite(p_cutoff)||p_cutoff<=0||p_cutoff>1)stop("Invalid p-value cutoff")
    # Gene-level screen only; every SNP remains in each retained gene's L1 likelihood.
    keep <- !is.na(x$row_metadata$neg_log10_min_p_additive)&
      x$row_metadata$neg_log10_min_p_additive > -log10(p_cutoff)
  }
  for(nm in c("log_L","log_BF","L"))x[[nm]] <- x[[nm]][keep,,drop=FALSE]
  for(nm in c("log_scale","log_null"))x[[nm]] <- x[[nm]][keep]
  x$row_metadata <- x$row_metadata[keep,,drop=FALSE];x$p_cutoff <- p_cutoff;x
}
