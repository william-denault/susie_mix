args <- commandArgs(TRUE)
code <- normalizePath(if(length(args))args[1]else"output/slider_prior_informed_online_zero_v2_2026-11-17/runtime",winslash="/")
.libPaths(c("tmp/package_restore_source_20261116/library","tmp/slider_prior_impl/library",.libPaths()))
for(p in c("susieR","susieRSlidePrior","data.table","matrixStats"))stopifnot(requireNamespace(p,quietly=TRUE))
source(file.path(code,"engine.R"));mb_load(code)
equal <- function(a,b)stopifnot(isTRUE(all.equal(a,b,tolerance=1e-9,check.attributes=FALSE)))
project <- tempfile("online_zero_");dir.create(project)
branch <- file.path(project,"workflows/slider_prior_informed_em");dir.create(branch,recursive=TRUE)
dir.create(file.path(branch,"code"));file.copy(file.path(code,"renamed_gene_map.csv"),file.path(branch,"code/renamed_gene_map.csv"))
root <- file.path(project,"results_slide_prior_informed_em");dir.create(root)
archive <- file.path(root,"archive/fixed");dir.create(archive,recursive=TRUE)
priors <- data.frame(tissue="Brain",matrix(.03,1,17,dimnames=list(NULL,spe_columns())))
priors$w_09 <- .52;mb_save(priors,file.path(archive,"priors.csv"),TRUE)
cohort <- list(Brain=list());attr(cohort,"tissue_errors") <- list()
empty <- list();attr(empty,"tissue_errors") <- list()
genes <- c("T","COLD","LATER","NONE")
cfg <- list(settings=spe_settings(),packages=mb_packages(),genes=genes,datadir="synthetic",
  cohorts=list(T=cohort,COLD=cohort,LATER=cohort,NONE=empty),
  map=mb_read(file.path(code,"renamed_gene_map.csv"))[FALSE,],source_project=project)
mb_save(cfg,file.path(branch,"source_model.rds"));mb_save(priors,file.path(branch,"source_priors.csv"),TRUE)
mb_fresh_model(branch)
set.seed(70);X<-matrix(rbinom(300*20,2,.35),300,20);colnames(X)<-paste0("snp",1:20)
y <- scale(X[,1]+(X[,1]==1))[,1]+rnorm(300)
calls <- list()
real_gene <- function(target_gene,tissue_priors,previous_result=NULL,frozen_cohort=NULL,...) {
  calls[[length(calls)+1L]] <<- list(gene=target_gene,cold=is.null(previous_result),prior=tissue_priors)
  a<-list(X=X,y=y,L=10,delta_grid=spe_grid(),delta_prior=spe_prior(tissue_priors,"Brain"),
    min_obs=5,standardize=FALSE,estimate_prior_method="EM",max_iter=5000,tol=1e-5)
  if(!is.null(previous_result))a$model_init<-previous_result$Brain$fit_slide_prior
  fit<-do.call(susieRSlidePrior::susie,a);fit$call<-NULL
  out<-list(Brain=list(fit_slide_prior=fit,sample_ids=as.character(1:300)))
  attr(out,"tissue_errors")<-list();out
}
old <- real_gene("seed",priors);attr(old,"em_iteration")<-0L
attr(old,"online_stage")<-1L;attr(old,"online_batch")<-1L
mb_save(old,file.path(archive,"T.rds"));mb_save(old,file.path(archive,"LATER.rds"))
seed <- data.frame(gene=c("T","LATER"),path=file.path(archive,c("T.rds","LATER.rds")),
  md5=mb_md5(file.path(archive,c("T.rds","LATER.rds"))),priors=file.path(archive,"priors.csv"),iteration=0L)
mb_save(seed,file.path(branch,"cold_seed.csv"),TRUE)
archive_hash <- mb_md5(seed$path)
mb_fresh_initialize(branch)
selections <- list(c("T","COLD"),c("LATER","NONE"),genes)
dir.create(file.path(branch,"plan"))
for(i in 1:3)writeLines(selections[[i]],file.path(branch,"plan",paste0(i,".txt")))
iteration <- c(0L,0L,1L);batch<-c(1L,2L,1L)
group<-paste0("../../results_slide_prior_informed_em/iteration_",sprintf("%03d",iteration))
plan<-data.frame(stage=1:3,phase="minibatch",iteration=iteration,pass=iteration+1L,batch=batch,rho=.8,
  group=group,directory=paste0(group,"/batches/batch_",sprintf("%03d",batch)),
  results_dir=paste0(group,"/results"),genes_file=paste0("plan/",1:3,".txt"))
mb_save(plan,file.path(branch,"stages.csv"),TRUE)
for(i in 0:1){d<-file.path(root,sprintf("iteration_%03d",i));dir.create(d);writeLines("{}",file.path(d,"ONLINE_OWNER.json"))}
calls <- list()
for(i in 1:3) {
  mb_prepare(branch);d<-file.path(branch,plan$directory[i]);input<-readRDS(file.path(d,"input.rds"))
  for(g in selections[[i]])mb_worker(branch,d,g,run_gene=real_gene)
  n<-length(calls);mb_worker(branch,d,selections[[i]][1],run_gene=real_gene);stopifnot(length(calls)==n)
  mb_commit(branch,d);state<-readRDS(file.path(branch,"state.rds"))
  counts<-as.matrix(mb_read(file.path(d,"counts.csv"))[,spe_columns(),drop=FALSE]);rownames(counts)<-"Brain"
  if(i==1L) {
    s0<-readRDS(file.path(d,"initial_counts_per_gene.rds"))
    equal(s0,as.matrix(priors[,spe_columns()])*sum(counts)/2)
    equal(state$S,.2*s0+.8*counts/2)
    equal(as.numeric(state$priors[1,spe_columns()]),.2*as.numeric(priors[1,spe_columns()])+.8*as.numeric(counts)/sum(counts))
    stopifnot(length(calls)==1L,calls[[1]]$gene=="COLD",calls[[1]]$cold)
    stopifnot(isTRUE(attr(readRDS(file.path(root,"iteration_000/results/T.rds")),"reused_fixed_prior_fit")))
  } else equal(state$S,.2*input$S+.8*counts/length(selections[[i]]))
  hash<-mb_md5(file.path(branch,"state.rds"));mb_commit(branch,d);stopifnot(mb_md5(file.path(branch,"state.rds"))==hash)
  mb_history(branch)
}
stopifnot(calls[[2]]$gene=="LATER",!calls[[2]]$cold,length(calls)==5L)
stopifnot(all(!vapply(calls[-1],`[[`,logical(1),"cold")))
stopifnot(identical(archive_hash,mb_md5(seed$path)))
h<-mb_read(file.path(root,"prior_history.csv"));stopifnot(all(h$phase=="minibatch"),all(h$rho==.8))
stopifnot(sum(h$prior_role=="after_update")==3L,!anyDuplicated(paste(h$iteration,h$batch,h$prior_role,h$tissue)))
for(i in 0:1)for(g in genes)stopifnot(file.exists(file.path(root,sprintf("iteration_%03d",i),"results",paste0(g,".rds"))))
# Zero-count tissues retain their previous prior; missing recorded seeds fail.
z<-matrix(0,1,17,dimnames=list("Brain",spe_columns()))
equal(mb_first_update(priors,z,2,.8)$priors,priors)
stopifnot(inherits(try(mb_check_warm(data.frame(path="nonexistent_seed.rds")),silent=TRUE),"try-error"))
cat("PASS: actual slider fits; first-batch exact rho=0.8; exact seed reuse; later seed refit;\n",
  "cold and warm paths; empty cohorts; zero mass; gene T; repeated workers/commits; histories; archive unchanged.\n")
