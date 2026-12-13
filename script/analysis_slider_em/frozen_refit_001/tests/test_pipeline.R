# Run from the project root with mixsqp and ggplot2 on the library path.
dir.create("tmp",showWarnings=FALSE)
code<-normalizePath("script/analysis_slider_em/frozen_refit_001",winslash="/")
source(file.path(code,"support/slider_em_utils.R"))
source(file.path(code,"support/frozen_prior_refit_functions.R"))
source(file.path(code,"pipeline.R"))
root<-tempfile("frozen_001_fixture_",tmpdir=normalizePath("tmp",winslash="/"))
dir.create(file.path(root,"source/inputs"),recursive=TRUE)
dir.create(file.path(root,"source/iteration_001/results"),recursive=TRUE)
dir.create(file.path(root,"l1/reports/full/summary"),recursive=TRUE)
dir.create(file.path(root,"l1/inputs"),recursive=TRUE)
grid<-seq(-1,1,length.out=17);genes<-paste0("G",1:12);source_genes<-genes;source_genes[2]<-"RENAMED_G2"
write.csv(data.frame(index=1:12,gene=source_genes,expression_id=paste0("ENSG",1:12,".2")),file.path(root,"source/inputs/genes.csv"),row.names=FALSE)
lm<-data.frame(index=1:12,gene=genes,expression_id=paste0("ENSG",1:12,".1"))
# Real-data regression: unrelated ambiguity must not abort exact matches, and
# repeated copies of the same identity must not block the renamed G2 fallback.
lm<-rbind(lm,lm[2,],data.frame(index=99L,gene="ALT_G1",expression_id="ENSG1.3"))
write.csv(lm,file.path(root,"l1/inputs/genes.csv"),row.names=FALSE)
make_fit<-function(i,tissue) {
  prior<-(1:17+i)/sum(1:17+i)
  q<-matrix(0,3,17);alpha<-matrix(0,3,3,dimnames=list(NULL,c("s1","s2","fixed")))
  for(l in 1:3) {
    free<-.02+exp(-10*(grid-((i%%3)-1)*.2-(l-1)*.1-(tissue=="Blood")*.1)^2)
    constant<-.13;normal<-constant+sum(prior*free)
    q[l,]<-prior*free/normal
    alpha[l,]<-c(.6,.4,0)*sum(q[l,])+c(0,0,constant/normal)
  }
  V<-c(1,.5,0);q[3,]<-0
  if(i==7){V[]<-0;q[,]<-0}
  list(delta_grid=grid,delta_prior=prior,delta_prior_counts=q,alpha=alpha,V=V,
    delta_forced=c(FALSE,FALSE,TRUE),input_p=3L,converged=i!=4)
}
for(i in 1:12) {
  ts<-lapply(c("Brain","Blood"),function(tissue){
    if(i==12&&tissue=="Blood")return(list(status="no_samples"))
    f<-make_fit(i,tissue)
    list(status=if(f$converged)"ok"else"iteration_cap",fit_slide_prior=f,snps=colnames(f$alpha),n=100L,sample_ids=as.character(1:100))
  });names(ts)<-c("Brain","Blood")
  ts$Empty<-list(status="no_samples")
  cp<-list(complete=TRUE,iteration=1L,index=i,gene=source_genes[i],batch=1L,tissues=ts)
  saveRDS(cp,file.path(root,"source/iteration_001/results",sprintf("gene_%06d.rds",i)))
}
p<-c(1e-8,1e-6,1e-4,1e-2,.1,NA,1e-10,1e-9,.2,1e-5,1e-3,1e-7)
pd<-expand.grid(gene=genes,tissue=c("Brain","Blood"),stringsAsFactors=FALSE)
pd$status<-"ok";pd$n<-100L;pd$neg_log10_min_p_additive<-rep(-log10(p),2)
# Contradictory raw p confirms preference for saved log p, avoiding underflow.
pd$min_p_additive<-1
write.csv(pd,file.path(root,"l1/reports/full/summary/gene_summary.csv"),row.names=FALSE)
s<-list(project_dir=root,results_root="source",iteration=1L,l1_root="l1",include_unfiltered=TRUE,
  p_cutoffs=c(1e-2,1e-4,1e-6),zero_pseudocount=2L,tissues=NULL,converged_only=FALSE,
  plot_zero_tol=1e-3,output_dir="analysis",resume=TRUE,publish_every_genes=5L,display_plots=FALSE,code_dir=code)
files<-list.files(file.path(root,"source/iteration_001/results"),full.names=TRUE)
before<-tools::md5sum(files)
r<-fr_run(s)
stopifnot(r$complete,nrow(r$priors)==2*4*2*17,nrow(r$scores)==2*4*2*4,
  all(r$priors$kkt_gap<1e-6),identical(before,tools::md5sum(files)))
# Exercise the shipped read-only preflight before intentional input corruption.
local({
  keys<-c("SUSIE_MIX_PROJECT_DIR","SUSIE_SLIDER_RESULTS_ROOT","SUSIE_L1_RESULTS_ROOT")
  old_env<-Sys.getenv(keys,unset=NA_character_)
  on.exit({Sys.unsetenv(keys);present<-!is.na(old_env)
    if(any(present))do.call(Sys.setenv,as.list(old_env[present]))},add=TRUE)
  Sys.setenv(SUSIE_MIX_PROJECT_DIR=root,SUSIE_SLIDER_RESULTS_ROOT="source",SUSIE_L1_RESULTS_ROOT="l1")
  source(file.path(code,"check_inputs.R"))
})
aud<-read.csv(file.path(r$output_dir,"fit_audit.csv"))
stopifnot(all(aud$pvalue_match[aud$gene=="RENAMED_G2"&aud$tissue!="Empty"]=="expression_id"))
stopifnot(all(aud$pvalue_match[aud$gene=="G1"&aud$tissue!="Empty"]=="exact_gene"))
identity_audit<-read.csv(file.path(r$output_dir,"gene_identity_audit.csv"))
stopifnot(identity_audit$fallback_status[identity_audit$source_gene=="G1"]=="ambiguous_expression_id")
empty<-read.csv(file.path(r$output_dir,"tissue_status.csv"));stopifnot(empty$status[empty$tissue=="Empty"]=="no_eligible_saved_fits")
co<-r$cohorts[r$cohorts$tissue=="Brain",]
stopifnot(identical(co$n_genes,c(12L,8L,6L,4L)))
for(tissue in names(r$fits))for(id in names(r$fits[[tissue]])) {
  f<-r$fits[[tissue]][[id]]
  if(f$unimodal)stopifnot(all(diff(f$prior[1:9])>=-1e-10),all(diff(f$prior[9:17])<=1e-10))
}
# Independently reproduce all-genes scores from the persisted relative likelihoods.
for(tissue in r$likelihood_index$tissue) {
  x<-readRDS(file.path(r$output_dir,r$likelihood_index$file[r$likelihood_index$tissue==tissue]))
  scores<-r$scores[r$scores$tissue==tissue&r$scores$evaluation_filter=="all_genes",]
  stopifnot(length(unique(scores$n_components))==1,all(scores$n_components==nrow(x$M)))
  for(i in seq_len(nrow(scores))) {
    f<-r$fits[[tissue]][[paste(scores$estimate_filter[i],scores$method[i],sep="__")]]
    ll<-sum(log(drop(x$M%*%f$prior)))
    stopifnot(abs(ll-scores$data_loglik[i])<1e-9,abs(ll+2*log(f$prior[9])-scores$penalized_loglik[i])<1e-9)
  }
}
cache<-list.files(file.path(r$output_dir,"checkpoints/genes"),full.names=TRUE)
cache_before<-file.info(cache)$mtime
r2<-fr_run(s)
stopifnot(identical(r$priors,r2$priors),identical(cache_before,file.info(cache)$mtime),
  readRDS(file.path(r$output_dir,"progress.rds"))$newly_read==0L)
bad_s<-s;bad_s$zero_pseudocount<-10L
stopifnot(inherits(try(fr_run(bad_s),silent=TRUE),"try-error"))
bad_cp<-readRDS(files[1]);bad_cp$complete<-FALSE;saveRDS(bad_cp,files[1])
stopifnot(inherits(try(fr_run(s),silent=TRUE),"try-error"))
s$output_dir<-"incomplete_test"
stopifnot(inherits(try(fr_run(s),silent=TRUE),"try-error"),
  file.exists(file.path(root,"incomplete_test/errors.csv")),!file.exists(file.path(root,"incomplete_test/refit.rds")))
cat("PASS: both methods, all four filters, 2 pseudocounts, strict thresholds, missing-p handling, gene aliases, no-fit tissues,\n")
cat("      identical evaluation rows and independent likelihood scores, resume, source preservation, changed-input/config rejection.\n")
cat("Fixture output:",r$output_dir,"\n")
