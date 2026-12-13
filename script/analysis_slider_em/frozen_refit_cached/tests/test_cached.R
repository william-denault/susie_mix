# Portable integration test; run from project root with mixsqp and ggplot2.
code<-normalizePath("script/analysis_slider_em/frozen_refit_cached",winslash="/")
for(f in c("helpers.R","optimizer.R","plots.R","pipeline.R","settings.R"))source(file.path(code,f))
dir.create("tmp",showWarnings=FALSE)
root<-tempfile("cached_fixture_",tmpdir=normalizePath("tmp",winslash="/"))
cache<-file.path(root,"cache");dir.create(file.path(cache,"checkpoints/genes"),recursive=TRUE)
grid<-seq(-1,1,length.out=17)
# An independently known simplex optimum: counts plus two zero pseudocounts.
counts<-c(1:8,12,8:1);M<-diag(17)[rep(1:17,counts),,drop=FALSE]
fit<-fc_fit(M,grid,FALSE,2)
truth<-counts;truth[9]<-truth[9]+2;truth<-truth/sum(truth)
stopifnot(max(abs(fit$prior-truth))<1e-7)
u<-fc_fit(M,grid,TRUE,2)
stopifnot(max(abs(u$prior-truth))<1e-5,u$kkt_gap<1e-6)
# A missing likelihood column must be reactivated by the independent fallback.
L<-rbind(M,diag(17)[rep(9,2),]);a<-truth;a[1]<-a[1]/2;a[2]<-a[2]+truth[1]/2
repaired<-fc_exchange(L,a,tol=1e-6)
stopifnot(repaired$kkt$gap<1e-6,max(abs(repaired$a-truth))<1e-6)
n<-8L;src<-data.frame(path=paste0("/UNAVAILABLE_RAW_FITS/gene_",1:n,".rds"),bytes=100+1:n,mtime=1000+1:n)
sm<-list(source=src,likelihood="fixture conditional likelihood ratios")
saveRDS(sm,file.path(cache,"manifest.rds"));nlp<-c(8,6,4,2,NA,1,9,5)
for(i in seq_len(n)) {
  pieces<-list();aud<-list()
  for(tissue in c("Adipose Tissue","Blood")) {
    gene<-paste0("G",i);prior<-rep(1/17,17)
    mat<-rbind(.1+exp(-10*(grid-(i%%3-1)*.2)^2),.1+exp(-5*(grid-.3)^2))
    mat<-mat/drop(mat%*%prior);V<-if(i==7)c(0,0)else c(.2,.1)
    cd<-data.frame(gene,tissue,component=1:2,V=V,used=V>0,neg_log10_p=nlp[i])
    gd<-data.frame(gene,tissue,status="converged",neg_log10_p=nlp[i],log_p=-log(10)*nlp[i])
    pieces[[tissue]]<-list(M=mat[V>0,,drop=FALSE],component=cd,
      prior=data.frame(gene,tissue,delta=grid,probability=prior),gene=gd)
    aud[[tissue]]<-gd
  }
  z<-list(source=src[i,,drop=FALSE],value=list(tissues=pieces,audit=fc_bind(aud),gene=paste0("G",i)),error=NULL)
  saveRDS(z,file.path(cache,"checkpoints/genes",sprintf("gene_%06d.rds",i)))
}
s<-cached_settings;s$project_dir<-root;s$cache_dir<-cache;s$output_dir<-file.path(root,"analysis")
s$code_dir<-code;s$display_plots<-FALSE
inputs<-list.files(cache,recursive=TRUE,full.names=TRUE);before<-tools::md5sum(inputs)
r<-fc_run(s)
stopifnot(r$complete,nrow(r$priors)==2*4*2*17,nrow(r$scores)==2*4*2*4,
  identical(before,tools::md5sum(inputs)),all(r$priors$kkt_gap<1e-6),
  file.exists(file.path(r$output_dir,"assembly.rds")),file.exists(file.path(r$output_dir,"COMPLETE.txt")),
  file.exists(file.path(r$output_dir,"plots/p_lt_1e-04/both_methods.png")))
co<-r$cohorts[r$cohorts$tissue=="Blood",]
stopifnot(identical(co$n_genes,c(8L,5L,4L,2L)),identical(co$n_components,c(14L,8L,6L,2L)))
for(ti in seq_len(nrow(r$likelihood_index))) {
  x<-readRDS(file.path(r$output_dir,r$likelihood_index$file[ti]));tissue<-x$tissue
  d<-r$scores[r$scores$tissue==tissue&r$scores$evaluation_filter=="all_genes",]
  stopifnot(all(d$n_components==14))
  for(i in seq_len(nrow(d))) {
    f<-r$fits[[tissue]][[paste(d$estimate_filter[i],d$method[i],sep="__")]]
    score<-sum(log(drop(x$M%*%f$prior)))
    stopifnot(abs(score-d$data_loglik[i])<1e-9,abs(score+2*log(f$prior[9])-d$penalized_loglik[i])<1e-9)
  }
}
# Avoid repeating rendering during resume/failure tests; real plot output above
# and the actual uploaded-tissue validation exercise the production renderer.
fc_plot<-function(...)invisible(NULL)
fitpaths<-list.files(file.path(r$output_dir,"fits"),full.names=TRUE)
mtime<-file.info(fitpaths)$mtime;r2<-fc_run(s)
stopifnot(identical(r$priors,r2$priors),identical(mtime,file.info(fitpaths)$mtime))
bad<-s;bad$zero_pseudocount<-10
stopifnot(inherits(try(fc_run(bad),silent=TRUE),"try-error"))
# One failed optimizer must leave both tissues assembled and 15 successful fits.
s$output_dir<-file.path(root,"recovery");real_fit<-fc_fit;calls<-0L
fc_fit<-function(...) {calls<<-calls+1L;if(calls==1L)stop("Injected optimizer failure");real_fit(...)}
stopifnot(inherits(try(fc_run(s),silent=TRUE),"try-error"))
partial<-readRDS(file.path(s$output_dir,"refit.rds"))
stopifnot(!partial$complete,nrow(partial$errors)==1L,nrow(partial$priors)==15*17,
  file.exists(file.path(s$output_dir,"assembly.rds")),!file.exists(file.path(s$output_dir,"COMPLETE.txt")))
fc_fit<-real_fit;recovered<-fc_run(s);stopifnot(recovered$complete,nrow(recovered$priors)==16*17)
# A missing compact checkpoint must fail before any fitting, without raw reads.
checkpoint<-file.path(cache,"checkpoints/genes/gene_000008.rds")
file.rename(checkpoint,paste0(checkpoint,".held"));s$output_dir<-file.path(root,"missing")
stopifnot(inherits(try(fc_run(s),silent=TRUE),"try-error"),!dir.exists(file.path(s$output_dir,"fits")))
file.rename(paste0(checkpoint,".held"),checkpoint)
cat("PASS: known optima, independent recovery, strict filters, cached assembly, common-cohort scores, resume, failure continuation, missing-cache rejection.\n")
cat("Fixture output:",r$output_dir,"\n")
