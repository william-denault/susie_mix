# Read-only helpers: no package installation, refitting, or automatic filtering.
slider_delta_grid <- function() seq(-1, 1, length.out=17L)

recover_slider_likelihoods <- function(records) {
  d <- as.data.frame(records)
  required <- c("gene","tissue","lead_type","snp","n","sigma2_null",
    "beta_prior_variance","lBF_slider","log_bf_add","posterior_mean_slider",
    "p_additive",sprintf("delta_prob_%02d",1:17))
  if(!all(required %in% names(d)))stop("Missing likelihood reconstruction fields")
  if(anyNA(d[c("gene","tissue","lead_type","snp")]) ||
     any(!d$lead_type %in% c("add","slider")))stop("Invalid lead identity")
  w <- as.matrix(d[sprintf("delta_prob_%02d",1:17)])
  storage.mode(w) <- "double"
  if(any(!is.finite(w)) || any(w<=0) || any(abs(rowSums(w)-1)>1e-9))
    stop("Posterior weights must be positive and normalized; zero/underflow cannot be reconstructed exactly")
  if(any(!is.finite(d$n)|d$n<3|d$n!=as.integer(d$n)) ||
     any(!is.finite(d$sigma2_null)|d$sigma2_null<=0) ||
     any(!is.finite(d$beta_prior_variance)) ||
     any(abs(d$beta_prior_variance/d$sigma2_null-.2)>1e-10) ||
     any(!is.finite(d$lBF_slider)) || any(!is.finite(d$log_bf_add)) ||
     any(!is.finite(d$posterior_mean_slider)) ||
     any(!is.finite(d$p_additive)|d$p_additive<0|d$p_additive>1))stop("Invalid frozen-model statistics")
  grid <- slider_delta_grid()
  # Uniform prior: w_ij = BF_ij / (17 * BF_i,mixture).
  log_BF <- sweep(log(w),1,d$lBF_slider+log(17),"+")
  if(any(abs(log_BF[,9]-d$log_bf_add)>1e-8) ||
     any(abs(drop(w %*% grid)-d$posterior_mean_slider)>1e-9))
    stop("Reconstructed likelihood disagrees with saved additive BF/posterior mean")
  # The frozen scan sets sigma2=var(centered y), so yy=(n-1)*sigma2.
  log_null <- -.5*(d$n*log(2*pi*d$sigma2_null)+(d$n-1))
  log_L <- sweep(log_BF,1,log_null,"+")
  log_scale <- if(nrow(d))apply(log_L,1,max) else numeric()
  L <- exp(sweep(log_L,1,log_scale,"-"))
  columns <- sprintf("delta_%+.3f",grid)
  row_ids <- paste(d$gene,d$tissue,d$lead_type,sep="::")
  if(anyDuplicated(row_ids))stop("Duplicate gene/tissue/lead identity")
  dimnames(log_L) <- dimnames(log_BF) <- dimnames(L) <- list(row_ids,columns)
  d$row_id <- row_ids
  list(delta_grid=grid,log_L=log_L,L=L,log_scale=log_scale,log_BF=log_BF,
       log_null=log_null,row_metadata=d,
       model=list(residual_variance="fixed var(y)",effect_variance="0.2 * var(y)",
         slider_prior="uniform 1/17",orientation="globally minor allele",
         likelihood="Gaussian beta-integrated density of centered y, conditional on frozen nuisance estimates",
         L_scaling="L[i,j] = exp(log_L[i,j] - log_scale[i]); log_L is the full log density"))
}

filter_slider_likelihoods <- function(x,p_cutoff=NULL) {
  nr <- nrow(x$log_L)
  if(nrow(x$row_metadata)!=nr || !identical(dim(x$L),dim(x$log_L)) ||
     !identical(as.character(rownames(x$log_L)),x$row_metadata$row_id))stop("Matrix/metadata rows are not aligned")
  if(is.null(p_cutoff))keep <- rep(TRUE,nr) else {
    if(length(p_cutoff)!=1 || !is.finite(p_cutoff) || p_cutoff<=0 || p_cutoff>1)
      stop("p_cutoff must be NULL or a single number in (0,1]")
    # Saved log p-values avoid underflow when changing very stringent cutoffs.
    if("neg_log10_p_add" %in% names(x$row_metadata))
      keep <- !is.na(x$row_metadata$neg_log10_p_add) & x$row_metadata$neg_log10_p_add > -log10(p_cutoff)
    else keep <- is.finite(x$row_metadata$p_additive) & x$row_metadata$p_additive<p_cutoff
  }
  for(nm in c("log_L","L","log_BF"))x[[nm]] <- x[[nm]][keep,,drop=FALSE]
  for(nm in c("log_scale","log_null"))x[[nm]] <- x[[nm]][keep]
  x$row_metadata <- x$row_metadata[keep,,drop=FALSE]
  x$p_cutoff <- p_cutoff
  x
}

read_slider_likelihoods <- function(results,tissue,lead_type=c("add","slider"),p_cutoff=NULL) {
  lead_type <- match.arg(lead_type)
  index <- read.csv(file.path(results,"tissue_index.csv"),stringsAsFactors=FALSE)
  hit <- which(index$tissue==tissue & index$lead_type==lead_type)
  if(length(hit)!=1)stop("Tissue/lead type not found; see tissue_index.csv")
  x <- readRDS(file.path(results,index$rds[hit]))
  if(!identical(x$tissue,tissue) || !identical(x$lead_type,lead_type))stop("Wrong matrix identity")
  filter_slider_likelihoods(x,p_cutoff)
}
