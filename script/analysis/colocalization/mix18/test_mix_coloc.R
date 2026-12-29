# Run from the project root. Uses only synthetic records and temporary outputs.
suppressPackageStartupMessages(library(data.table))
setDTthreads(1L)
for (f in c("slider_em_utils","agreement_functions","followup_fits","followup_coloc"))
  source(file.path("script/analysis_slider_npmle_unimod",paste0(f,".R")))
source("script/generate_summary/susie_mix/mix_snp.R")
source("script/scan_tissue_attempt/em_utils.R")
here <- "script/analysis/colocalization/mix18"
for (f in c("mix_coloc.R","mix_summary.R","cache.R")) source(file.path(here,f))

# The two strongest SNPs are correlated. Only the second has a retained
# recessive predictor. Their coding weights conditional on SNP differ.
set.seed(20261222)
n <- 180L
p <- 120L
ids <- paste0("chr1_", 1:p, "_C_T_b38")
snps <- paste0(ids, "_C")
X <- matrix(as.numeric(rbinom(n*p,2,.3)),n,dimnames = list(NULL,snps))
X[,2] <- X[,1]
classes <- c("additive","recessive","dominant")
map <- c(1:p,2:11,1:100)
m <- data.frame(predictor_index=seq_along(map),snp=snps[map],coding=rep(classes,c(p,10,100)))
m$predictor_name <- paste0(m$snp, "__",m$coding)
a <- m[1:p,]
a$predictor_name <- snps
prior <- setNames(c(.9,.01,.09), classes)
w <- em_predictor_weights(m$coding, prior, m$predictor_name)
fit <- function(b, weights, offset=0) {
  colnames(b) <- names(weights)
  z <- b + rep(log(weights + offset), each=nrow(b))
  normalizer <- apply(z,1,fc_lse)
  list(alpha=exp(z-normalizer),pi=weights,V=rep(1,nrow(b)),
       lbf=normalizer,lbf_variable=b,converged=TRUE)
}
base <- fit(matrix(c(24,23,rep(-2,p-2)),1), setNames(rep(1/p,p),snps))
base$sets <- list(cs=list(L1=1:2),cs_index=1L,purity=data.frame(min.abs.corr=1))
lb <- matrix(-2,1,nrow(m))
lb[1,c(1,2,p+1)] <- c(24,22,27)
mk <- function(offset=0) list(susie_add=base,weighted_fit_mix=fit(lb,w,offset),
    weighted_mix_prior_weights=w,mix_coding_prior=prior,n_ind=n,
    mix_predictor_map=m,add_predictor_map=a)
g <- data.frame(gene="GENE",trait="ad",signal="1",snp=ids,
                lbf=c(25,25,rep(-2,p-2)))
analyze <- function(x, cut=NULL, mixed=mc18_fit(x, X), evidence=g)
  mc18_analyze("GENE","Brain",x,mixed,"chr1_0",fc_prepare_gwas(evidence),cut)
for (offset in c(0,sqrt(.Machine$double.eps))) {
  x <- mk(offset)
  mixed <- mc18_fit(x,X)
  z <- analyze(x, mixed=mixed)
  stopifnot(all(z$coloc_pairs$status=="ok"),
            z$coloc_changes$switched[1],z$coloc_changes$supported_switch[1],
            nrow(z$coloc_changes)==2L,z$regions$n_matched_cs==1L)
  expected <- vapply(1:p,function(j) weighted.mean(exp(lb[1,map==j]), (w+offset)[map==j]), 0)
  stopifnot(max(abs(log(expected) - mixed$lbf_variable[1,])) < 1e-10,
            mixed$source==if (offset>0) "lbf_variable_pi_plus_eps" else "lbf_variable_pi")
  # Independently enumerate H0-H4. Alpha includes the SNP prior and may
  # differ from the uniform-prior BF probabilities used for colocalization.
  post <- mixed$alpha[1,]
  stopifnot(max(abs(post-expected/sum(expected))) > .001)
  joint <- outer(expected,exp(g$lbf))
  prob <- c(1,1e-4*sum(expected),1e-4*sum(exp(g$lbf)),
            1e-8*sum(joint[row(joint)!=col(joint)]),1e-5*sum(diag(joint)))
  r <- subset(z$coloc_pairs,model=="mix")
  stopifnot(max(abs(unlist(r[paste0("H",0:4)])-prob/sum(prob)))<1e-10,
            abs(r$top_pp-max(diag(joint))/sum(diag(joint)))<1e-10)
  # Cached purity must produce the same exact results as dosage LD.
  saved <- mix_snp_fit(x$weighted_fit_mix,map,m$coding,X)$cs_summary
  replay <- mc18_fit(x,collapsed=mx_cached(x,saved))
  stopifnot(identical(analyze(x,.5),analyze(x,.5,replay)))
  saved$purity <- NA_real_
  saved$retained <- FALSE
  replay <- mc18_fit(x,collapsed=mx_cached(x,saved))
  stopifnot(analyze(x,NULL,replay)$regions$n_mix==1L, analyze(x,.5,replay)$regions$n_mix==0L)
}

x <- mk()
invalid <- function(obj, reason) {
  z <- analyze(obj)
  p <- subset(z$coloc_pairs,model=="mix")
  stopifnot(p$lbf_status==reason, p$status=="missing_eqtl_lbf",is.na(p$H4),
            z$regions$n_mix_lbf_unavailable==1L,
            all(z$coloc_changes$transition=="unassessed"))
}
y <- x
y$weighted_fit_mix$lbf_variable <- NULL
invalid(y,"invalid_or_missing_lbf_variable")
y <- x
y$weighted_fit_mix$lbf <- y$weighted_fit_mix$lbf + .1
invalid(y,"lbf_normalizer_mismatch")
y <- x
y$weighted_fit_mix$lbf_variable[1,2] <- 26
invalid(y,"lbf_alpha_mismatch")
y <- x
y$weighted_fit_mix$pi <- rev(w)
invalid(y,"missing_or_invalid_predictor_prior")
y <- x
y$mix_coding_prior[1:2] <- c(.85,.06)
invalid(y,"predictor_prior_mismatch")
y <- x
y$weighted_fit_mix$V[] <- 0
y$susie_add$sets <- list(cs=NULL)
null <- analyze(y,mixed=mc18_fit(y))
stopifnot(!NROW(null$coloc_pairs),null$regions$n_mix==0L,null$regions$n_additive==0L)
low <- analyze(x,evidence=g[-1,])
stopifnot(all(low$coloc_pairs$status=="low_eqtl_mass"))
low <- analyze(x,evidence=transform(g, snp=replace(snp,1,"chr1_99999_C_T_b38")))
stopifnot(all(low$coloc_pairs$status=="low_gwas_mass"))

# Synthesize two matched Slider contrasts to test the four-way join. A
# tied winner drops out of four-way switch rates but stays in H4 counts.
archive <- tempfile()
sc <- file.path(archive,"all_reported")
dir.create(sc,recursive=TRUE)
z <- analyze(x)
old <- as.data.table(z$coloc_changes)
setnames(old,gsub("mix","slider",names(old)))
old[,method:="npmle"]
other <- copy(old)
other[,method:="unimodal"]
other[,slider_top_snp:=NA_character_]
fwrite(rbind(old,other),file.path(sc,"coloc_changes.csv"),na="NA")
out <- mc18_summary(z,tempfile(),archive)
stopifnot(nrow(out$four_model_matched)==1L,nrow(out$four_model_summary)==12L,
          all(out$four_model_matched$all_supported),!out$four_model_matched$all_unique,
          all(out$four_model_summary$all_supported_unique==0L),
          out$four_model_summary[reference=="additive" & alternative=="mix" & trait=="all",
                                 pair_switches]==1L)
old[,additive_H4:=0]
fwrite(rbind(old,other),file.path(sc,"coloc_changes.csv"),na="NA")
stopifnot(inherits(try(mc18_summary(z,tempfile(),archive),silent=TRUE),"try-error"))

# Optional end-to-end smoke test with a local SuSiE 0.14.2 source checkout.
args <- commandArgs(trailingOnly=TRUE)
if (length(args)) {
  core <- new.env(parent=globalenv())
  core$colSds <- function(x) apply(x,2,sd)
  for (name in c("initialize.R","single_effect_regression.R","sparse_multiplication.R",
                 "update_each_effect.R","elbo.R","estimate_residual_variance.R",
                 "susie_utils.R","susie.R")) sys.source(file.path(args[1],"R",name),core)
  D <- cbind(X,1*(X[,2:11]==2),1*(X[,1:100]>0))
  colnames(D) <- m$predictor_name
  response <- X[,3] + .6*X[,6] + rnorm(n)
  x$susie_add <- core$susie(X,response,L=3,min_abs_corr=0)
  x$weighted_fit_mix <- core$susie(D,response,L=3,prior_weights=w,min_abs_corr=0)
  z <- analyze(x)
  stopifnot(z$regions$n_mix>0L,z$regions$n_mix_lbf_unavailable==0L,
            z$regions$mix_bf_source=="lbf_variable_pi_plus_eps")
  message("Weighted SuSiE source fit passed.")
}
message("MIX SNP marginalization, coloc, QC and four-model contrasts passed.")
