#!/usr/bin/env Rscript
# No GTEx data, PLINK or Slurm required. Run from the bundle's parent.
source("kank3_additive/refit.R")
stopifnot(requireNamespace("susieR"), requireNamespace("susieRSlidePrior"))
stopifnot(packageVersion("susieR")=="0.14.2",packageVersion("susieRSlidePrior")=="0.3.0")
set.seed(91L)
n <- 211L
p <- 40L
X <- matrix(rbinom(n*p,2,.35),n,p)
storage.mode(X) <- "double"
colnames(X) <- paste0("chr19_",8300000L+seq_len(p),"_A_C_b38_A")
rownames(X) <- paste0("fictional_",seq_len(n))
y <- X[,8]*1.8 - X[,19]*1.3 + rnorm(n,.0,.6)
d <- list(X=X,y=y,mean_read=23.1,median_read=20)
a <- fit_additive(d)
s <- susieRSlidePrior::susie(X,y,L=10L,standardize=FALSE,
        estimate_prior_method="EM",min_obs=5L,delta_grid=seq(-1,1,length.out=17L),
        delta_prior=rep(1/17,17),min_abs_corr=.5,max_iter=100L,tol=1e-4,verbose=FALSE)
r <- as.numeric(cor(X,d$y))
stat <- abs(r)*sqrt((nrow(X)-2)/pmax(0,1-r*r))
v <- list(status="ok",snps=colnames(X),n=n,n_snps=p,sample_ids=rownames(X),
          mean_read=d$mean_read,median_read=d$median_read,fit_slide_prior=s,
          min_pv=min(2*pt(stat,df=n-2,lower.tail=FALSE)))
stopifnot(identical(check_slider(v,d),s))
fail <- function(expr) stopifnot(inherits(try(expr,silent=TRUE),"try-error"))
w <- v
w$sample_ids <- rev(v$sample_ids)
fail(check_slider(w,d))
w <- v
w$snps <- rev(v$snps)
fail(check_slider(w,d))
w <- v
w$fit_slide_prior$genotype_counts[1,1] <- w$fit_slide_prior$genotype_counts[1,1]+1
fail(check_slider(w,d))
bad <- d
bad$y <- rev(d$y)
fail(check_slider(v,bad))
tmp <- tempfile()
saveRDS(list(gene="KANK3",error="Synthetic sentinel"),tmp)
stopifnot(grepl("Synthetic sentinel",baseline_audit(tmp)))
saveRDS(list(),tmp)
stopifnot(grepl("No saved",baseline_audit(tmp)))
z <- compare(list(additive=a,npmle=s,unimodal=s),X)
stopifnot(nrow(z$regions)==2L,all(z$regions$n_common_snps==p),nrow(z$pips)==3L*p,
          all(z$sets$lbf_status=="ok"),length(a$sets$cs)>0L,length(s$sets$cs)>0L,
          all(abs(z$regions$likelihood_difference-2*(ell(s)-ell(a)))<1e-8),
          all(!is.na(z$components$nearest_additive_lead_bp[z$components$model!="additive"])))
expected <- subset(z$sets,model!="additive")
validate_export(z,expected)
expected$lead_lbf[1] <- 0
fail(validate_export(z,expected))
a$sets <- NULL
zero <- compare(list(additive=a,npmle=s,unimodal=s),X)
stopifnot(all(zero$regions$n_cs_additive==0L),all(is.na(zero$components$nearest_additive_lead_bp)))
message("Passed additive, Slider, alignment, posterior, missing-baseline, zero-set and score checks.")
