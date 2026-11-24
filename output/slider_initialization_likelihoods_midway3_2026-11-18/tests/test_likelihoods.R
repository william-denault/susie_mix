a <- commandArgs(TRUE)
bundle <- normalizePath(if(length(a))a[1]else"output/slider_initialization_likelihoods_midway3_2026-11-18",winslash="/",mustWork=TRUE)
source(file.path(bundle,"likelihood_helpers.R"))
source("output/slider_initialization_attempt_midway3_2026-11-17/scan_core.R")
source(file.path(bundle,"export_likelihoods.R"))
invisible(loadNamespace("data.table"))
equal <- function(a,b,tol=1e-9)stopifnot(isTRUE(all.equal(a,b,tolerance=tol,check.attributes=FALSE)))
reject <- function(expr)stopifnot(inherits(tryCatch({force(expr);NULL},error=identity),"error"))
records <- function(z) {
  names(z)[match(c("p_add","log_bf_slider","delta_mean"),names(z))] <- c("p_additive","lBF_slider","posterior_mean_slider")
  z$gene <- paste0("GENE_",seq_len(nrow(z)));z$tissue <- "Tissue A";z$lead_type <- "add";z$status <- "ok";z
}
set.seed(23);n <- 70L
X <- matrix(rbinom(n*7,2,.35),n,7,dimnames=list(NULL,paste0("snp",1:7)))
y <- 1.5*(X[,1]+.625*(X[,1]==1))+rnorm(n)
d <- records(ia_scan(X,y));x <- recover_slider_likelihoods(d)
yc <- y-mean(y);V <- .2*var(y);sigma2 <- var(y)
# Independent full n x n Gaussian density using Cholesky, not the scan formula.
direct <- matrix(NA_real_,ncol(X),17)
for(i in seq_len(ncol(X)))for(j in 1:17) {
  z <- X[,i]+slider_delta_grid()[j]*(X[,i]==1);z <- z-mean(z)
  covariance <- diag(sigma2,n)+V*tcrossprod(z)
  ch <- chol(covariance)
  direct[i,j] <- -.5*(n*log(2*pi)+2*sum(log(diag(ch)))+sum(backsolve(ch,yc,transpose=TRUE)^2))
}
equal(x$log_L,direct,1e-10)
equal(sweep(log(x$L),1,x$log_scale,"+"),x$log_L,1e-11)
equal(exp(x$log_BF-apply(x$log_BF,1,max))/rowSums(exp(x$log_BF-apply(x$log_BF,1,max))),as.matrix(d[ia_weights()]))
equal(apply(x$L,1,max),rep(1,nrow(d)))
# Same objective differences and gradients for full and row-scaled likelihoods.
objective <- function(prior)sum(log(drop(x$L%*%prior))+x$log_scale)
prior <- seq_len(17);prior <- prior/sum(prior)
equal(objective(prior)-objective(rep(1/17,17)),sum(log(drop(x$L%*%prior)))-sum(log(rowMeans(x$L))))
equal(filter_slider_likelihoods(x,NULL)$log_L,x$log_L)
x$row_metadata$p_additive <- c(1e-8,1e-6,1e-5,0,1,.02,.03)
x$row_metadata$neg_log10_p_add <- c(8,6,5,400,0,-log10(.02),-log10(.03))
filtered <- filter_slider_likelihoods(x,1e-6)
equal(filtered$row_metadata$gene,c("GENE_1","GENE_4"))
equal(filtered$log_L,x$log_L[c(1,4),,drop=FALSE])
equal(filter_slider_likelihoods(x,1e-300)$row_metadata$gene,"GENE_4")
reject(filter_slider_likelihoods(x,0));reject(filter_slider_likelihoods(x,NA_real_))
empty <- recover_slider_likelihoods(d[FALSE,]);stopifnot(identical(dim(empty$log_L),c(0L,17L)))
equal(dim(filter_slider_likelihoods(empty,1e-6)$log_L),c(0L,17L))
for(field in c("log_bf_add","posterior_mean_slider","beta_prior_variance")) {
  bad <- d;bad[[field]][1] <- bad[[field]][1]+.1;reject(recover_slider_likelihoods(bad))
}
bad <- d;bad$delta_prob_01[1] <- 0;reject(recover_slider_likelihoods(bad))
bad <- d;bad$delta_prob_01[1] <- NA_real_;reject(recover_slider_likelihoods(bad))
# High-signal 866-sample case still recovers positive tails without a floor.
set.seed(12);G <- matrix(rbinom(866*2,2,.4),866,2,dimnames=list(NULL,c("a","b")))
strong <- records(ia_scan(G,100*(G[,1]+(G[,1]==1))+rnorm(866,sd=.01)))
stopifnot(all(is.finite(recover_slider_likelihoods(strong)$log_L)))

# Full export from unchanged original-style summaries: two tissues, two genes,
# both lead choices, one unavailable row, strict filtering and empty matrices.
dir.create("tmp",showWarnings=FALSE)
root <- tempfile("likelihood_fixture_",tmpdir=normalizePath("tmp",winslash="/"));dir.create(root)
dir.create(file.path(root,"summary"));dir.create(file.path(root,"inputs"))
two <- d[1:2,]
z <- do.call(rbind,lapply(c("Tissue A","Tissue/B"),function(t)do.call(rbind,lapply(c("add","slider"),function(type) {
  out <- two;out$tissue <- t;out$lead_type <- type;out
}))))
z$status[z$tissue=="Tissue/B"] <- "too_few_samples"
cols <- c("gene","tissue","lead_type","p_additive","lBF_slider","posterior_mean_slider")
for(nm in cols[4:6])z[[nm]][z$status!="ok"] <- NA_real_
z <- z[order(z$gene,z$tissue,z$lead_type),]
saveRDS(z,file.path(root,"summary/lead_snps_details.rds"))
saveRDS(z[cols],file.path(root,"summary/lead_snps_all.rds"))
con <- gzfile(file.path(root,"summary/lead_snps_all.csv.gz"),"wt");write.csv(z[cols],con,row.names=FALSE);close(con)
saveRDS(list(tissues=c("Tissue A","Tissue/B")),file.path(root,"inputs/READY.rds"))
write.csv(data.frame(index=1:2,gene=two$gene),file.path(root,"inputs/genes.csv"),row.names=FALSE)
before <- tools::md5sum(list.files(root,recursive=TRUE,full.names=TRUE))
out <- file.path(root,"export")
export_slider_likelihoods(root,out,file.path(bundle,"likelihood_helpers.R"))
equal(unname(tools::md5sum(names(before))),unname(before))
copied_hash <- unname(tools::md5sum(file.path(out,"lead_snps_all.rds")))
original_hash <- unname(tools::md5sum(file.path(root,"summary/lead_snps_all.rds")))
equal(copied_hash,original_hash)
index <- read.csv(file.path(out,"tissue_index.csv"));stopifnot(nrow(index)==4L,sum(index$n_rows)==4L,sum(index$n_unavailable)==4L)
aa <- read_slider_likelihoods(out,"Tissue A","add")
bb <- read_slider_likelihoods(out,"Tissue A","slider")
equal(aa$log_L,bb$log_L)
equal(nrow(read_slider_likelihoods(out,"Tissue/B","slider",1e-6)$log_L),0L)
reject(read_slider_likelihoods(out,"missing","add"))
con <- gzfile(file.path(out,index$log_likelihood_csv[1]),"rt");csv <- read.csv(con,check.names=FALSE);close(con)
equal(as.matrix(csv[colnames(aa$log_L)]),aa$log_L)
cat("PASS: direct Gaussian likelihoods; posterior/BF reconstruction; scaling; 866-sample extreme signal; filtering boundaries/log p-values; corruption rejection; empty matrices; full export and unchanged inputs.\n")
cat("Fixture:",root,"\n")
