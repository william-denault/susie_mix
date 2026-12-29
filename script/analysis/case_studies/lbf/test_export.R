# Rscript --vanilla script/analysis/case_studies/lbf/test_export.R
source("script/analysis/case_studies/lbf/export.R")
root <- tempfile("lbf-fixture-")
dir.create(root)
write_csv <- function(d,p) {
  dir.create(dirname(p),recursive=TRUE,showWarnings=FALSE)
  write.csv(d,p,row.names=FALSE)
}
scan <- file.path(root,"slider_fit_npmle_unimod")
targets <- file.path(root,"targets.csv")
write_csv(data.frame(gene="TEST",tissue=c("A","B","C"),file="gene_000008.rds"),targets)
snps <- c("snpa","snpb","snpc")
make_fit <- function(model,sets) {
  alpha <- rbind(c(.95,.03,.02),c(.02,.46,.52))
  colnames(alpha) <- snps
  pi <- rep(1/3,3)
  lbf <- c(1000,8)
  bf <- log(alpha*3)+lbf
  if (model=="additive") lbf <- lbf+log(1+3*sqrt(.Machine$double.eps))
  cs <- list(L2=2:3,L1=1)[seq_len(sets)]
  list(alpha=alpha,lbf=lbf,lbf_variable=bf,pi=pi,pip=1-apply(1-alpha,2,prod),
       elbo=c(-80,-60)+if (model=="additive") 0 else 4,KL=c(3,4),
       sets=list(cs=cs,cs_index=c(2L,1L)[seq_len(sets)],
                 purity=data.frame(min.abs.corr=c(.43,1),row.names=c("L2","L1"))))
}
baseline <- function(n) list(n_ind=100,susie_add=make_fit("additive",n),
  add_predictor_map=data.frame(predictor_index=3:1,predictor_name=rev(snps),snp=rev(snps)))
dir.create(file.path(root,"results"))
saveRDS(list(A=baseline(1),C=baseline(0)),file.path(root,"results","TEST.rds"))
for (m in c("npmle","unimodal")) {
  dest <- file.path(scan,"current",m,"iteration_001","results")
  dir.create(dest,recursive=TRUE)
  sl <- function(n) {
    fit <- make_fit(m,n)
    if (m=="npmle") return(list(n=100,snps=snps,fit_slide_prior=fit))
    pred <- paste0("predictor_",seq_along(snps))
    colnames(fit$alpha) <- colnames(fit$lbf_variable) <- pred
    list(sample_ids=seq_len(100),fit_slide_prior=fit,
         predictor_map=data.frame(predictor_index=3:1,predictor_name=rev(pred),snp=rev(snps)))
  }
  z <- list(gene="TEST",index=8L,complete=TRUE,method=m,tissues=list(A=sl(2),B=sl(1),C=sl(0)))
  saveRDS(z,file.path(dest,"gene_000008.rds"))
  ref <- file.path(scan,"summaries",m,"vs_susie1.0")
  write_csv(data.frame(gene="TEST",tissue=c("A","B","C"),
       status=c("comparable","fit_unavailable","comparable"),
       sample_check=c("counts_match_ids_unavailable","unavailable","ids_match"),
       additive_status=c("ok","missing_tissue","ok"),slider_status="ok",
       n_cs_additive=c(1,NA,0),n_cs_slider=c(2,1,0),n_additive=c(100,NA,100),n_slider=100,
       n_snps_additive=c(3,NA,3),n_snps_slider=3,n_common_snps=c(3,0,3),
       likelihood_difference=c(8,NA,8)),file.path(ref,"agreement_summary.csv"))
  pip <- make_fit(m,2)$pip
  write_csv(data.frame(gene="TEST",tissue=c("A","A","A","B"),
       model=c("additive","slider","slider","slider"),cs_number=c(1,1,2,1),
       cs=c("L2","L2","L1","L2"),component=c(2,2,1,2),n_snps=c(2,2,1,2),
       purity=c(.43,.43,1,.43),lead_index=c(3,3,1,3),
       lead_snp=snps[c(3,3,1,3)],lead_pip=pip[c(3,3,1,3)]),file.path(ref,"agreement_cs.csv"))
}
out <- case_export(targets,"test",root)
sets <- read.csv(file.path(out,"sets.csv"))
regions <- read.csv(file.path(out,"regions.csv"))
stopifnot(nrow(sets)==7L,sum(sets$high_purity)==2L,all(sets$lbf_status=="ok"),
          sum(sets$model=="additive")==1L,all(sets$component_lbf[sets$high_purity]==1000),
          same(sets$lead_lbf[1],8+log(3*.52)),nrow(regions)==6L,
          all(is.na(regions$likelihood_difference[regions$tissue=="B"])),
          file.exists(file.path(out,"COMPLETE")))
fails <- function(e) inherits(try(force(e),silent=TRUE),"try-error")
stopifnot(fails(case_export(targets,"test",root)))
f <- make_fit("npmle",2)
f$lbf <- NULL
stopifnot(component_bf(f,1,1,"npmle")$lbf_status=="missing_component")
f$lbf_variable[1,1] <- -10
stopifnot(fails(component_bf(f,1,1,"npmle")))
f$lbf_variable <- NULL
stopifnot(component_bf(f,1,1,"npmle")$lbf_status=="missing_both")
path <- file.path(ref,"agreement_cs.csv")
bad <- read.csv(path)
bad$lead_snp[2] <- "wrong"
write_csv(bad,path)
stopifnot(fails(case_export(targets,"broken",root)),
          !dir.exists(file.path(root,"summary","analysis","case_lbf_broken")))
message("Case log BF tests passed.")
