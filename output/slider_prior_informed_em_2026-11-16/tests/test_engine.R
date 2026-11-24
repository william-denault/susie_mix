args <- commandArgs(TRUE)
code <- normalizePath(if(length(args))args[1]else if(file.exists("engine.R"))"."else"output/slider_prior_informed_em_2026-11-16",winslash="/")
.libPaths(c("tmp/package_restore_source_20261116/library","tmp/slider_prior_impl/library",.libPaths()))
for(p in c("susieR","susieRSlidePrior","data.table","matrixStats"))stopifnot(requireNamespace(p,quietly=TRUE))
source(file.path(code,"engine.R"));mb_load(code)
equal <- function(a,b)stopifnot(isTRUE(all.equal(a,b,tolerance=1e-9,check.attributes=FALSE)))
project <- tempfile("informed_engine_");dir.create(project)
branch <- file.path(project,"workflows/slider_prior_informed_em");dir.create(branch,recursive=TRUE)
dir.create(file.path(branch,"code"))
file.copy(file.path(code,"renamed_gene_map.csv"),file.path(branch,"code/renamed_gene_map.csv"))
root <- file.path(project,"results_slide_prior_informed_em");dir.create(root)
oldroot <- file.path(project,"results_slide_prior_em");dir.create(oldroot)
writeLines("Existing results preserved",file.path(oldroot,"sentinel"))
old_hash <- mb_md5(file.path(oldroot,"sentinel"))
priors <- data.frame(tissue="Brain",matrix(.15/16,1,17,dimnames=list(NULL,spe_columns())))
priors$w_09 <- .85
cohort <- list(Brain=list());attr(cohort,"tissue_errors")<-list()
empty <- list();attr(empty,"tissue_errors")<-list()
cfg <- list(settings=spe_settings(),packages=mb_packages(),genes=c("G","T","NONE"),
  datadir="unused_in_synthetic_fit",cohorts=list(G=cohort,T=cohort,NONE=empty),
  map=mb_read(file.path(code,"renamed_gene_map.csv"))[FALSE,],source_project=project)
mb_save(cfg,file.path(branch,"source_model.rds"));mb_save(priors,file.path(branch,"source_priors.csv"),TRUE)
mb_fresh_model(branch)
for(i in 0:2) {d<-file.path(root,sprintf("iteration_%03d",i));dir.create(d);writeLines("{}",file.path(d,"ONLINE_OWNER.json"))}
dir.create(file.path(branch,"plan"))
selections <- list(cfg$genes,c("G","T"),"NONE",cfg$genes)
for(i in 1:4)writeLines(selections[[i]],file.path(branch,"plan",paste0(i,".txt")))
iteration <- c(0L,1L,1L,2L);group<-paste0("../../results_slide_prior_informed_em/iteration_",sprintf("%03d",iteration))
plan<-data.frame(stage=1:4,phase=c("bootstrap",rep("minibatch",3)),iteration=iteration,
  pass=iteration,batch=c(1L,1L,2L,1L),rho=c(0,.8,.8,.8),group=group,
  directory=paste0(group,"/batches/batch_",c("001","001","002","001")),
  results_dir=paste0(group,"/results"),genes_file=paste0("plan/",1:4,".txt"))
mb_save(plan,file.path(branch,"stages.csv"),TRUE);mb_fresh_initialize(branch)
initial<-readRDS(file.path(branch,"state.rds"));equal(initial$priors$w_09,.52)
equal(as.numeric(initial$priors[1,spe_columns()[-9]]),rep(.03,16))

set.seed(70);X<-matrix(rbinom(300*20,2,.35),300,20);colnames(X)<-paste0("snp",1:20)
y<-scale(X[,1]+(X[,1]==1))[,1]+rnorm(300)
calls <- list()
real_gene <- function(target_gene,tissue_priors,previous_result=NULL,frozen_cohort=NULL,...) {
  calls[[length(calls)+1L]] <<- list(cold=is.null(previous_result),frozen=frozen_cohort)
  a<-list(X=X,y=y,L=10,delta_grid=spe_grid(),delta_prior=spe_prior(tissue_priors,"Brain"),
    min_obs=5,standardize=FALSE,estimate_prior_method="EM",max_iter=5000,tol=1e-5)
  if(!is.null(previous_result))a$model_init<-previous_result$Brain$fit_slide_prior
  fit<-do.call(susieRSlidePrior::susie,a);fit$call<-NULL
  out<-list(Brain=list(fit_slide_prior=fit,sample_ids=as.character(1:300)))
  attr(out,"tissue_errors")<-list();out
}
for(i in 1:4) {
  mb_prepare(branch);d<-file.path(branch,plan$directory[i]);input<-readRDS(file.path(d,"input.rds"))
  for(g in selections[[i]])mb_worker(branch,d,g,run_gene=real_gene)
  # Repeat a completed worker without refitting; the receipt is reconstructed.
  before_calls<-length(calls);mb_worker(branch,d,selections[[i]][1],run_gene=real_gene)
  stopifnot(length(calls)==before_calls)
  mb_commit(branch,d);state<-readRDS(file.path(branch,"state.rds"))
  counts<-as.matrix(mb_read(file.path(d,"counts.csv"))[,spe_columns(),drop=FALSE]);rownames(counts)<-"Brain"
  if(i==1) {
    equal(state$priors,initial$priors)
    equal(state$S,as.matrix(initial$priors[,spe_columns()])*sum(counts)/3)
    stopifnot(all(vapply(calls,`[[`,logical(1),"cold")),all(vapply(calls,function(x)!is.null(x$frozen),logical(1))))
  } else equal(state$S,.2*input$S+.8*counts/length(selections[[i]]))
  hash<-mb_md5(file.path(branch,"state.rds"));mb_commit(branch,d)
  stopifnot(mb_md5(file.path(branch,"state.rds"))==hash)
  mb_history(branch)
}
stopifnot(all(!vapply(calls[-(1:2)],`[[`,logical(1),"cold")))
stopifnot(mb_md5(file.path(oldroot,"sentinel"))==old_hash)
history<-mb_read(file.path(root,"prior_history_long.csv"))
stopifnot(!anyDuplicated(paste(history$iteration,history$batch,history$prior_role,history$tissue,history$slider_index)))
stopifnot(all(history$rho[history$phase=="minibatch"]==.8))
for(i in 0:2)stopifnot(file.exists(file.path(root,sprintf("iteration_%03d",i),"results/T.rds")))
cat("PASS: cold initialization, exact 52/3 prior, real slider fits, count-scale-only initialization,\n",
    "warm-start iterations, empty-cohort update, gene T receipts, repeat-safe workers/commits,\n",
    "per-iteration histories, old-run isolation and retained fits.\n")
