# A null phenotype is generated once per sample size. It has no true delta.
wg_design <- function(pilot=FALSE) {
  x <- expand.grid(magnitude=c(0,.10,.25,.50), k=1:3, pve=wg_pve,
                   KEEP.OUT.ATTRS=FALSE)
  x <- rbind(data.frame(magnitude=NA_real_,k=0L,pve=0),x)
  d <- do.call(rbind,lapply(c(150L,250L,500L),function(n) data.frame(n=n,x)))
  d$cell <- seq_len(nrow(d))
  d$scenario <- ifelse(d$k==0,"null",sprintf("%.2f",d$magnitude))
  stopifnot(nrow(d)==3L+36L*length(wg_pve),sum(d$k)==72L*length(wg_pve),
            all((d$k==0)==(d$pve==0)),!anyDuplicated(wg_pve))
  if(pilot) {
    levels <- rep(wg_pve,length.out=4L)
    d <- subset(d,k==0 | (k==1 & pve==levels[1] & magnitude==0) |
        (k==2 & pve==levels[2] & magnitude==.10) |
        (k==3 & pve==levels[3] & magnitude==.25) |
        (k==3 & pve==levels[4] & magnitude==.50))
    stopifnot(nrow(d)==15L)
  }
  rownames(d) <- NULL
  d
}

wg_loci_with_settings <- function(source,profile) {
  # Restrict to the recorded scan, retaining gene-specific fit settings.
  loci <- wg_locus_plan(source,400L)
  m <- match(loci$gene,profile$genes$gene)
  stopifnot(!anyNA(m),!anyDuplicated(profile$genes$gene))
  loci$fit_max_iter <- as.integer(profile$genes$fit_max_iter[m])
  loci$fit_tol <- as.numeric(profile$genes$fit_tol[m])
  stopifnot(all((loci$fit_max_iter==100L & loci$fit_tol==1e-4) |
                (loci$fit_max_iter==1000L & loci$fit_tol==1e-5)))
  tissues <- sort(rownames(profile$priors),method="radix")
  stopifnot(length(tissues)==21L,!anyDuplicated(tissues),
            !any(tissues %in% c("Kidney","Ovary","Prostate","Testis","Uterus","Vagina")))
  set.seed(196001L)
  loci$tissue <- sample(rep(tissues,length.out=nrow(loci)))
  loci$block <- ceiling(loci$rep_id/2)
  loci
}

# Six pilot loci across the two iteration policies. Pilot results are kept apart.
wg_pilot_ids <- function(loc) {
  short <- which(loc$fit_max_iter==100L)
  long <- which(loc$fit_max_iter==1000L)
  nlong <- min(2L,length(long))
  sort(c(head(short,6L-nlong),head(long,6L-min(length(short),6L-nlong))))
}

wg_draw <- function(groups,id) {
  stopifnot(identical(names(groups),c("150","250","500")))
  set.seed(1600000L+id)
  slots <- sample.int(length(groups[[1]]$eligible),3L)
  beta <- sample(c(-1,1),3L,replace=TRUE)
  noise <- rnorm(500L)
  sex <- rbinom(500L,1L,.5)
  set.seed(1800000L+ceiling(id/2))
  signs <- sample(c(-1,1),3L,replace=TRUE) * if(id%%2L) 1 else -1
  idx <- lapply(groups,function(g) g$eligible[slots])
  for(n in names(groups)) {
    X <- groups[[n]]$X
    stopifnot(nrow(X)==as.integer(n),identical(colnames(X)[idx[[n]]],
      colnames(groups[[1]]$X)[idx[[1]]]))
  }
  list(index=idx,beta=beta,noise=noise,signs=signs,sex=sex)
}

wg_phenotype <- function(X,draw,d,scale_mode) {
  i <- seq_len(d$k)
  j <- draw$index[[as.character(d$n)]][i]
  delta <- draw$signs[i]*d$magnitude
  eps <- draw$noise[seq_len(d$n)]
  signal <- numeric(d$n)
  if(length(i)) {
    G <- X[,j,drop=FALSE]
    Z <- G+sweep(1*(G==1),2L,delta,"*")
    u <- drop(scale(Z) %*% draw$beta[i])
    v <- var(u)
    if(!is.finite(v) || v<1e-12) return(NULL)
    signal <- u*sqrt(d$pve/v)
  }
  stopifnot(abs(var(signal)-d$pve)<1e-9)
  y <- signal+sqrt(1-d$pve)*eps
  if(scale_mode=="rank") {
    # Optional sensitivity. Positive simulated continuous abundance,
    # equal library sizes and a simulated binary covariate. Use scan code.
    id <- as.character(seq_len(d$n))
    dat <- data.frame(SUBJID=id,count=exp(y),total_read_count=1,SEX=draw$sex[seq_len(d$n)])
    q <- ia_pheno(dat,id)
    stopifnot(q$status=="ok",identical(q$ids,id))
    y <- q$y
  }
  stopifnot(length(y)==d$n,all(is.finite(y)),var(y)>0,scale_mode %in% c("gaussian","rank"))
  list(y=as.numeric(y),truth=j,delta=delta)
}

wg_truth <- function(groups,draw) {
  do.call(rbind,lapply(names(groups),function(n) {
    j <- draw$index[[n]]
    G <- groups[[n]]$X[,j,drop=FALSE]
    data.frame(n=as.integer(n),causal=1:3,snp=colnames(G),beta_sign=draw$beta,
      delta_sign=draw$signs,maf=pmin(colMeans(G)/2,1-colMeans(G)/2),row.names=NULL)
  }))
}
