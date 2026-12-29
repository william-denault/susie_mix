# Synthetic checks only. Use the same engine and fit settings as in production.
source("cyp27_v1/run.R")
sd_load_models(bundle=bundle,setup=TRUE,need_data_table=TRUE)
scan <- Sys.getenv("REFIT_SCAN","slider_fit_npmle_unimod/runtime/scan")
impl <- new.env(parent=globalenv())
for(k in c("scan_core.R","slide_prior_em_utils.R","fit_helpers.R"))
  sys.source(file.path(scan,k),envir=impl)
s <- impl$spe_settings()
s$L <- 2L
s$max_iter <- 100L
prior <- rep(1/17,17)
set.seed(22)
X <- matrix(as.numeric(rbinom(100*24,2,.37)),100)
colnames(X) <- c(unname(tags),paste0("s",5:24))
rownames(X) <- paste0("donor",seq_len(nrow(X)))
y <- 2*(X[,1]+.85*(X[,1]==1))+.3*X[,2]+rnorm(100,sd=.6)
make <- function(X,y,tissue) {
  set.seed(s$seed)
  f <- impl$em_fit(X,y,prior,s)
  ans <- run_tissue(tissue,"npmle",list(X=X,y=y),f,prior,s,impl)
  stopifnot(all(ans$reference$replay_pip<1e-8),nrow(ans$filters)==4*nrow(ans$fits))
  ans
}
a <- make(X,y,"Lung")
print(a$contrasts)
stopifnot(a$contrasts$two_tags_full,!a$contrasts$two_tags_fixed,a$contrasts$two_tags_primary_only,
          !a$contrasts$two_tags_s_only,a$contrasts$two_tags_s_fixed,
          a$contrasts$fixed_s<a$contrasts$full_s-.5)
b <- make(X,y+X[,2],"Skin")
stopifnot(b$contrasts$two_tags_fixed)
# Proxies and pre-existing third effects. An exact SNP constraint must
# leave a perfect proxy eligible. A block constraint must affect both.
set.seed(77)
X3 <- matrix(as.numeric(rbinom(240*40,2,.37)),240)
colnames(X3) <- c(unname(tags),paste0("s",5:40))
X3[,5] <- X3[,1]
y3 <- 1.8*(X3[,1]+.6*(X3[,1]==1))+.85*X3[,2]+1.2*X3[,4]+rnorm(240,sd=.5)
s$L <- 3L
set.seed(s$seed)
f <- impl$em_fit(X3,y3,prior,s)
g <- target("Skin",X3,f)
m <- plans("Skin",g,ncol(X3))
stopifnot(length(g$Pset)==2,5 %in% m$primary_fixed,!5 %in% m$primary_ld_fixed)
x <- make(X3,y3,"Skin")
stopifnot(is.finite(x$contrasts$fixed_proxy))
g$O <- 4L
g$S <- g$local <- c(2L,3L)
stopifnot(classify(list(1,2:3,4),g)$three_distinct,
          classify(list(1,c(2,4)),g)$s_status=="merged with thyroid L1",
          classify(list(1:3,4),g)$s_status=="merged with primary",
          classify(list(1,3,4),g)$s_status=="partner only",
          !classify(list(2:3,4),g)$p)
s$L <- 2L
miss <- make(X[,-1],y,"Control")
stopifnot(miss$contrasts$result=="primary SNP unavailable")
no_tag <- make(X[,-(2:3)],y,"Control")
stopifnot(is.na(no_tag$contrasts$two_tags_full),no_tag$contrasts$full_status=="unavailable")
null <- make(X,rnorm(100),"Control")
stopifnot(!null$contrasts$two_tags_full)
# End-to-end use of the original sample construction, both priors and masks.
s$L <- 10L
set.seed(10)
X <- matrix(as.numeric(rbinom(240*30,2,.35)),240)
colnames(X) <- c(unname(tags),paste0("s",5:30))
rownames(X) <- paste0("d",1:240)
X[,3] <- X[,2]
y <- 1.5*(X[,1]+.65*(X[,1]==1))+X[,2]+.90*X[,4]+rnorm(240,sd=.4)
gene <- list(gene="CYP4F11",X=X,ia_pheno=impl$ia_pheno,
  cov=data.frame(SUBJID=rownames(X),SMTS="Thyroid",total_read_count=1000,
       SEX=rep(1:2,120),count=round(20*exp(y/2))))
d <- make_design(gene,"Thyroid",s)
set.seed(s$seed)
old <- impl$em_fit(d$X,d$y,prior,s)
rho <- abs(cor(d$X,d$y))
v <- list(status="ok",n=nrow(X),n_snps=ncol(X),sample_ids=rownames(X),snps=colnames(X),
  mean_read=d$mean_read,median_read=d$median_read,fit_slide_prior=old,
  min_pv=min(2*pt(rho*sqrt(238/(1-rho^2)),238,lower.tail=FALSE)))
z <- list(settings=s,tissues=setNames(list(v,v),focus))
pr <- data.frame(tissue="Thyroid",as.list(setNames(prior,impl$spe_columns())))
shared <- list(impl=impl,m=list(priors=list(npmle=pr,unimodal=pr)))
r <- analyze(gene,shared,list(npmle=z,unimodal=z),"Thyroid")
stopifnot(nrow(r$contrasts)==2,all(r$reference$shared_n_adrenal==240),nrow(r$fits)>=16)
# Exercise both archive sizes with synthetic labels. No real data enters test.R.
tmp <- tempfile("cyp27_fixture_")
dir.create(tmp)
xx <- lapply(c(focus,paste0("mock",3:27)),function(t) lapply(r,function(u) {
  if(nrow(u)) u$tissue <- t
  u
}))
files <- c(test="cyp27_v1/test.R")
hashes <- setNames(unname(tools::md5sum(files)),names(files))
invisible(capture.output(publish(xx[1:2],file.path(tmp,"focus"),files,hashes)))
invisible(capture.output(publish(xx,file.path(tmp,"all"),files,hashes)))
stopifnot(all(file.exists(file.path(tmp,c("focus.zip","review.zip")))))
for(n in c("focus.zip","review.zip")) {
  a <- unzip(file.path(tmp,n),list=TRUE)
  stopifnot(nrow(a)==9,!any(grepl("rds|donor",a$Name)))
}
message("All synthetic cyp27 checks passed.")
