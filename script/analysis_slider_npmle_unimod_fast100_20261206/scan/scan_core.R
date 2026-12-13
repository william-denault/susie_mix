# Independent univariate regressions. No multi-SNP fit or slider-prior EM.
ia_grid <- function() seq(-1,1,length.out=17L)
ia_weights <- function() sprintf("delta_prob_%02d",1:17)
ia_save <- function(x,path) {
  dir.create(dirname(path),recursive=TRUE,showWarnings=FALSE)
  tmp <- paste0(path,".tmp.",Sys.getpid());saveRDS(x,tmp,compress="gzip")
  if(!file.rename(tmp,path))stop("Cannot publish ",path)
}
ia_csv <- function(x,path,sep=",") {
  dir.create(dirname(path),recursive=TRUE,showWarnings=FALSE)
  tmp <- paste0(path,".tmp.",Sys.getpid())
  data.table::fwrite(x,tmp,sep=sep,na="NA")
  if(!file.rename(tmp,path))stop("Cannot publish ",path)
}
ia_md5 <- function(path) unname(tools::md5sum(path))
ia_text <- function(x,path) {
  tmp <- paste0(path,".tmp.",Sys.getpid());writeLines(x,tmp)
  if(!file.rename(tmp,path))stop("Cannot publish ",path)
}
ia_read <- function(path,...) {
  if(grepl("[.]gz$",path)) data.table::fread(cmd=paste("gzip -dc --",shQuote(path)),...)
  else data.table::fread(file=path,...)
}
ia_ranknorm <- function(x) qnorm((rank(x,na.last="keep")-.5)/sum(!is.na(x)))
ia_pheno <- function(pheno,genotype_ids,min_samples=50L) {
  ids <- intersect(pheno$SUBJID,genotype_ids)
  pheno <- pheno[match(ids,pheno$SUBJID),,drop=FALSE]
  keep <- is.finite(pheno$count)&is.finite(pheno$total_read_count)&pheno$total_read_count>0&!is.na(pheno$SEX)
  pheno <- pheno[keep,,drop=FALSE]
  if(nrow(pheno)<min_samples)return(list(status="too_few_samples",n=nrow(pheno)))
  normalized <- ia_ranknorm(log1p(pheno$count/(pheno$total_read_count/mean(pheno$total_read_count))))
  pheno$normalized <- normalized
  y <- ia_ranknorm(resid(lm(normalized~SEX,data=pheno)))
  if(!is.finite(var(y))||var(y)<=1e-12)return(list(status="zero_phenotype_variance",n=nrow(pheno)))
  list(status="ok",y=y,ids=as.character(pheno$SUBJID),n=nrow(pheno),
       mean_read=mean(pheno$count),median_read=median(pheno$count))
}
ia_qc <- function(X,maf_min=.05,hwe_threshold=1e-8) {
  stopifnot(is.matrix(X),!is.null(colnames(X)),!anyDuplicated(colnames(X)))
  complete <- colSums(is.na(X))==0L
  if(any(!is.na(X)&!X%in%c(0,1,2)))stop("Expected 0/1/2 hard-call genotypes")
  af <- colMeans(X,na.rm=FALSE)/2
  flip <- is.finite(af)&af>.5
  X[,flip] <- 2-X[,flip,drop=FALSE]
  maf <- colMeans(X)/2;n <- nrow(X)
  n0 <- colSums(X==0);n1 <- colSums(X==1);n2 <- colSums(X==2)
  e0 <- n*(1-maf)^2;e1 <- n*2*maf*(1-maf);e2 <- n*maf^2
  chi <- (n0-e0)^2/e0+(n1-e1)^2/e1+(n2-e2)^2/e2
  hwe <- pchisq(chi,1,lower.tail=FALSE)
  keep <- complete&is.finite(maf)&maf>maf_min&(!is.finite(hwe)|hwe>=hwe_threshold)
  keep[is.na(keep)] <- FALSE
  audit <- data.frame(snp=colnames(X),complete=complete,flipped_to_minor=flip,maf_global=maf,hwe_p_global=hwe,passed_global_qc=keep)
  list(X=X[,keep,drop=FALSE],audit=audit,retained=audit[keep,,drop=FALSE])
}
ia_scan <- function(X,y,scaled_beta_variance=.2,chunk_size=2048L) {
  stopifnot(nrow(X)==length(y),length(y)>2L,ncol(X)>0L,
            all(is.finite(X)),all(X%in%c(0,1,2)),all(is.finite(y)),scaled_beta_variance>0)
  n <- length(y);y <- y-mean(y);yy <- sum(y*y);sigma2 <- var(y)
  if(!is.finite(sigma2)||sigma2<=0)stop("Invalid phenotype variance")
  V <- scaled_beta_variance*sigma2;grid <- ia_grid();parts <- list()
  for(first in seq.int(1L,ncol(X),by=chunk_size)) {
    ii <- first:min(ncol(X),first+chunk_size-1L)
    G <- X[,ii,drop=FALSE];H <- 1*(G==1)
    sx <- colSums(G);sh <- colSums(H)
    xx <- colSums(G*G)-sx*sx/n;hh <- sh-sh*sh/n;xh <- sh-sx*sh/n
    if(any(xx<=0))stop("Constant genotype reached association scan")
    xy <- as.numeric(crossprod(y,G));hy <- as.numeric(crossprod(y,H))
    beta <- xy/xx;rss <- pmax(0,yy-xy*xy/xx)
    se <- sqrt(rss/((n-2)*xx));t <- abs(beta/se)
    logp <- log(2)+pt(t,df=n-2,lower.tail=FALSE,log.p=TRUE)
    logbf <- vapply(grid,function(d) {
      ss <- pmax(0,xx+2*d*xh+d*d*hh);tt <- xy+d*hy;tt[ss==0] <- 0
      q <- 1+V*ss/sigma2
      .5*(V*tt*tt/(sigma2*sigma2*q)-log1p(V*ss/sigma2))
    },numeric(length(ii)))
    if(length(ii)==1L)logbf <- matrix(logbf,nrow=1L)
    peak <- apply(logbf,1,max)
    w <- exp(logbf-peak);norm <- rowSums(w);w <- w/norm
    mu <- as.numeric(w%*%grid);sd <- sqrt(pmax(0,as.numeric(w%*%(grid^2))-mu^2))
    cum <- t(apply(w,1,cumsum))
    lo <- grid[max.col(cum>=.025,ties.method="first")]
    hi <- grid[max.col(cum>=.975,ties.method="first")]
    n1 <- sh;n2 <- colSums(G==2);n0 <- n-n1-n2
    out <- data.frame(snp=colnames(G),n=n,n0=n0,n1=n1,n2=n2,
      low_genotype_count=pmin(n0,n1,n2)<5,maf_tissue=sx/(2*n),
      beta_add=beta,se_add=se,p_add=exp(logp),neg_log10_p_add=-logp/log(10),
      log_bf_slider=peak+log(norm)-log(length(grid)),log_bf_add=logbf[,9],
      delta_mean=mu,delta_sd=sd,delta_q025=lo,delta_q975=hi,
      sigma2_null=sigma2,beta_prior_variance=V,stringsAsFactors=FALSE,row.names=NULL)
    colnames(w) <- ia_weights();parts[[length(parts)+1L]] <- cbind(out,w)
  }
  result <- as.data.frame(data.table::rbindlist(parts))
  if(any(abs(rowSums(result[ia_weights()])-1)>1e-10)||any(!is.finite(result$delta_mean)))stop("Invalid slider posterior")
  result
}
ia_select <- function(results) {
  a <- order(-results$neg_log10_p_add,results$snp,method="radix")[1]
  b <- order(-results$log_bf_slider,results$snp,method="radix")[1]
  out <- results[c(a,b),,drop=FALSE]
  out$selection <- c("additive_p_lead","slider_bf_lead")
  out$same_lead_snp <- a==b
  rownames(out) <- NULL;out
}
ia_placeholder <- function(gene,tissue,status,n=NA_integer_) {
  data.frame(gene=gene,tissue=tissue,selection=c("additive_p_lead","slider_bf_lead"),
             status=status,snp=NA_character_,n=n,stringsAsFactors=FALSE)
}
