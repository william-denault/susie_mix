# Native small-data integration test. Requires the pre-existing local expression fixture.
.libPaths(c("C:/Users/willi/AppData/Local/R/win-library/4.6",.libPaths()))
project<-normalizePath(getwd(),winslash="/")
here<-file.path(project,"script/analysis_slider_npmle_unimod_reuse100_20261206")
for(f in c("settings.R","common.R","scan_core.R","slide_prior_em_utils.R","fit_helpers.R","prepare.R","worker.R","reuse.R"))source(file.path(here,"scan",f))
reject<-function(x)stopifnot(inherits(tryCatch({force(x);NULL},error=identity),"error"))
cache<-normalizePath("tmp/l1_workflow_b494312d3c77/cache",winslash="/",mustWork=TRUE)
fixture<-tempfile("npmle_unimodal_scan_",tmpdir=file.path(project,"tmp"));dir.create(fixture)
fixture<-normalizePath(fixture,winslash="/")
code<-file.path(fixture,"script/analysis_slider_npmle_unimod_reuse100_20261206")
dir.create(dirname(code),recursive=TRUE);stopifnot(file.copy(here,dirname(code),recursive=TRUE))
for(d in c("smooth/inputs","smooth/environment","smooth/iteration_001/results","results_slide_prior_em/iteration_025/results","boot/bootstrap","results","scratch"))dir.create(file.path(fixture,d),recursive=TRUE,showWarnings=FALSE)
for(d in c("smooth/iteration_001/results","results_slide_prior_em/iteration_025/results","results"))
  saveRDS(list(test_placeholder=TRUE),file.path(fixture,d,"preflight_fixture.rds"))
ready<-readRDS(file.path(cache,"inputs/READY.rds"));genes<-read.csv(file.path(cache,"inputs/genes.csv"),colClasses=c(chromosome="character"))
old<-list(settings=spe_settings(),tissues=ready$tissues,genes=genes,slider_version="0.3.0")
saveRDS(old,file.path(fixture,"smooth/model.rds"));writeLines(cache,file.path(fixture,"smooth/CACHE_ROOT"))
loadNamespace("susieRSlidePrior");writeLines(dirname(getNamespaceInfo("susieRSlidePrior","path")),file.path(fixture,"smooth/environment/library.path"))
idx<-data.frame(tissue=ready$tissues,tissue_id=1:2)
saveRDS(list(complete=TRUE,selected=list(index=idx)),file.path(fixture,"boot/results.rds"))
grid<-seq(-1,1,length.out=17)
np<-rep(0,17);np[c(5,9,12)]<-c(.1,.7,.2)
un<-rep(0,17);un[7:11]<-c(.05,.15,.5,.2,.1)
for(i in 1:2) {
  weights<-list(NPMLE=rbind(np,np,np),Unimodal0=rbind(un,un,un))
  weights$NPMLE[2,c(5,9)]<-c(.2,.6)
  summ<-do.call(rbind,lapply(names(weights),function(k)data.frame(tissue=ready$tissues[i],method=k,delta=grid,bootstrap_mean=colMeans(weights[[k]]))))
  b<-list(tissue=ready$tissues[i],grid=grid,weights=weights,accepted=list(NPMLE=rep(TRUE,3),Unimodal0=rep(TRUE,3)),
    complete=TRUE,summary=summ,n_genes=2L,n_original_components=3L)
  dest<-file.path(fixture,"boot/bootstrap",sprintf("tissue_%03d",i));dir.create(dest);saveRDS(b,file.path(dest,"bootstrap_result.rds"))
}
s<-ns_settings;s$project_dir<-fixture;s$bootstrap_dir<-"boot";s$smooth_root<-"smooth";s$expected_genes<-3L;s$expected_tissues<-2L
stopifnot(s$max_iter==100L,s$tol==1e-4);s$expression_plots<-FALSE;s$reuse_roots<-character()
# Existing stricter outputs and manifests are independent, read-only artifacts.
legacy<-file.path(fixture,"slider_fit_npmle_unimod/npmle/iteration_001/results")
dir.create(legacy,recursive=TRUE)
saveRDS(list(complete=TRUE,tol=1e-5,max_iter=1000L),file.path(legacy,"gene_000001.rds"))
legacy_files<-list.files(file.path(fixture,"slider_fit_npmle_unimod"),recursive=TRUE,full.names=TRUE)
legacy_hashes<-tools::md5sum(legacy_files)
writeLines(c("ns_settings <-",capture.output(dput(s))),file.path(code,"scan/settings.R"))
s<-ns_resolve(s);before<-tools::md5sum(list.files(cache,recursive=TRUE,full.names=TRUE))
m<-ns_prepare(s);stopifnot(nrow(m$genes)==3L,length(m$tissues)==2L,m$settings$L==10L,
  abs(m$priors$npmle$w_05[1]-(.1+.2+.1)/3)<1e-12,m$priors$npmle$w_01[1]==0,
  identical(m$priors$unimodal$w_09,rep(.5,2)))
stopifnot(identical(ns_prepare(s),m))
bad<-s;bad$expected_genes<-2L;reject(ns_prepare(bad))
set.seed(35);n<-120L;G<-matrix(rbinom(n*12,2,.35),n,12);storage.mode(G)<-"double"
colnames(G)<-sprintf("chr1_%d_A_C_b38_C",1:12*100);rownames(G)<-sprintf("GTEX-%05d",1:n)
extracts<-calls<-0L;fail_once<-TRUE
extractor<-function(meta,ready,settings,scratch) {
  extracts<<-extracts+1L;q<-ia_qc(G,settings$min_maf,settings$hwe_thresh)
  list(X=q$X,audit=list(n_retained=ncol(q$X)))
}
fitter<-function(...) {
  a<-list(...);calls<<-calls+1L
  stopifnot(is.null(a$model_init),a$estimate_prior_variance,a$estimate_residual_variance,a$L==10L,
    a$max_iter==100L,a$tol==1e-4)
  if(fail_once){fail_once<<-FALSE;stop("Injected one-tissue failure")}
  do.call(susieRSlidePrior::susie,a)
}
stopifnot(!ns_gene(s,m,1L,file.path(fixture,"scratch"),fit_fun=fitter,extractor=extractor,methods="npmle"),extracts==1L,
  !file.exists(ns_fit_path(s,"unimodal",1L)))
stopifnot(ns_gene(s,m,1L,file.path(fixture,"scratch"),fit_fun=fitter,extractor=extractor,methods="unimodal"),extracts==2L)
saved<-ns_md5(ns_fit_path(s,"unimodal",1L));count<-calls
stopifnot(ns_gene(s,m,1L,file.path(fixture,"scratch"),fit_fun=fitter,extractor=extractor,methods="npmle"),calls==count+1L,
  identical(saved,ns_md5(ns_fit_path(s,"unimodal",1L))))
count<-calls;ex<-extracts
stopifnot(ns_gene(s,m,1L,file.path(fixture,"scratch"),fit_fun=fitter,extractor=extractor),calls==count,extracts==ex)
reject(ns_check_complete(s))
for(i in 2:3)for(method in c("npmle","unimodal"))
  stopifnot(ns_gene(s,m,i,file.path(fixture,"scratch"),fit_fun=fitter,extractor=extractor,methods=method))
ns_check_complete(s,hash=TRUE)
for(method in c("npmle","unimodal"))for(i in 1:3)ns_single_worker(s,method,i,file.path(fixture,"scratch"))
ns_scheduler_inventory(s)
inventory<-read.csv(file.path(s$output_root,"scheduler/tasks.csv"))
stopifnot(nrow(inventory)==6L,all(inventory$complete),!anyDuplicated(inventory$key))
# Reject incompatible manifests instead of migrating or mixing numerical settings.
fit_md5<-ns_md5(ns_fit_path(s,"npmle",1L))
unknown<-m;unknown$code[1]<-"unrecognized";saveRDS(unknown,file.path(s$output_root,"manifest.rds"))
reject(ns_prepare(s));saveRDS(m,file.path(s$output_root,"manifest.rds"))
wrong<-s;wrong$tol<-1e-5;wrong$max_iter<-1000L;reject(ns_prepare(wrong))
stopifnot(identical(fit_md5,ns_md5(ns_fit_path(s,"npmle",1L))),
  identical(legacy_hashes,tools::md5sum(legacy_files)))
stopifnot(identical(before,tools::md5sum(list.files(cache,recursive=TRUE,full.names=TRUE))))
for(method in c("npmle","unimodal"))for(i in 1:3) {
  z<-readRDS(ns_fit_path(s,method,i));stopifnot(z$complete)
  for(t in ready$tissues)stopifnot(isTRUE(all.equal(as.numeric(z$tissues[[t]]$fit_slide_prior$delta_prior),spe_prior(m$priors[[method]],t),tolerance=1e-12)))
}
# Full production task coverage (including index 18263) is tested in Python.
# Baseline fixtures for end-to-end summary and dedicated SuSiE comparison paths.
cov<-readRDS(file.path(cache,"inputs/covariates.rds"))
for(i in 1:3) {
  inp<-readRDS(file.path(cache,"inputs/genes",sprintf("gene_%06d.rds",i)));cov$count<-inp$count;add<-list()
  for(t in ready$tissues) {
    ph<-ia_pheno(cov[cov$SMTS==t,,drop=FALSE],rownames(G),50L);X<-G[ph$ids,,drop=FALSE]
    f<-susieR::susie(X,ph$y,L=10,standardize=FALSE,max_iter=100,min_abs_corr=.5)
    add[[t]]<-list(susie_add=f,add_predictor_map=data.frame(predictor_index=1:12,predictor_name=colnames(X),snp=colnames(X),coding="additive"),
      sample_ids=ph$ids,n_ind=ph$n)
  }
  saveRDS(add,file.path(fixture,"results",paste0(genes$gene[i],".rds")))
}
Sys.setenv(SUSIE_MIX_PROJECT_DIR=fixture,NS_METHOD="npmle",NS_BASELINE="0")
for(f in c("01_summarize_delta.R","02_summarize_cross_tissue.R","04_explore_summaries.R","06_plot_clustered_correlations.R",
           "03_summarize_comparisons.R","07_summarize_agreement.R","08_explore_agreement.R","05_plot_cases.R")) {
  Sys.setenv(NS_BASELINE=if(substr(f,1,2)%in%c("03","05","07","08"))"1"else"0")
  message("INTEGRATION ",f)
  sys.source(file.path(code,f),envir=new.env(parent=globalenv()))
}
stopifnot(file.exists(file.path(s$summary_root,"npmle/delta_summary.rds")),
  file.exists(file.path(s$summary_root,"npmle/cross_tissue_summary.rds")),
  file.exists(file.path(s$summary_root,"npmle/vs_susie1.0/comparison_summary.rds")),
  file.exists(file.path(s$summary_root,"npmle/vs_susie1.0/agreement_summary.rds")))
cat("PASS: native two-prior L=10 fits, exact bootstrap means/zero support, variance estimation, cold starts, per-tissue failure/retry,\n",
  "single-method isolation, tol=1e-4/max_iter=100, completed-fit reuse, scheduler inventory/receipts, preserved old results,\n",
  "unchanged input cache, summaries and dedicated baseline outputs.\nFixture: ",fixture,"\n",sep="")
