args <- commandArgs(TRUE)
bundle <- normalizePath(if(length(args))args[1]else"output/slider_prior_informed_midway3_smoke_2026-11-17",winslash="/")
.libPaths(c("tmp/package_restore_source_20261116/library","tmp/slider_prior_impl/library",.libPaths()))
invisible(lapply(c("susieR","susieRSlidePrior","data.table","matrixStats"),loadNamespace))
source(file.path(bundle,"runtime/engine.R"));mb_load(file.path(bundle,"runtime"))
source(file.path(bundle,"smoke.R"))
smoke_synthetic()
work <- tempfile("smoke_r_");dir.create(work)
old <- file.path(work,"production_sentinel");writeLines("untouched",old);old_md5 <- mb_md5(old)
genes <- c("A","T","C")
files <- file.path(work,paste0(genes,".bin"))
for(i in 1:3)writeBin(as.raw(rep(1,i)),files[i])
cohort <- list(Brain=list());attr(cohort,"tissue_errors") <- list()
stopifnot(identical(unname(smoke_select(genes,setNames(rep(list(cohort),3),genes),files)),1:3))
prior <- data.frame(tissue="Brain",matrix(.03,1,17,dimnames=list(NULL,spe_columns())))
prior$w_09 <- .52
set.seed(70);X <- matrix(rbinom(300*20,2,.35),300,20);colnames(X) <- paste0("snp",1:20)
y <- scale(X[,1]+(X[,1]==1))[,1]+rnorm(300)
calls <- 0L
fit_gene <- function(target_gene,tissue_priors,previous_result=NULL,frozen_cohort=NULL,max_iter,...) {
  stopifnot(is.null(previous_result),identical(frozen_cohort,cohort),max_iter==5000,
            tissue_priors$w_09==.52,all(unlist(tissue_priors[,spe_columns()[-9]])==.03))
  calls <<- calls+1L
  fit <- susieRSlidePrior::susie(X=X,y=y,L=10,delta_grid=spe_grid(),delta_prior=spe_prior(prior,"Brain"),
            min_obs=5,standardize=FALSE,estimate_prior_method="EM",max_iter=5000,tol=1e-5)
  out <- list(Brain=list(fit_slide_prior=fit,sample_ids=as.character(1:300)))
  attr(out,"tissue_errors") <- list();out
}
cfg <- list(settings=spe_settings(),packages=mb_packages(),genes=genes,datadir="unused_for_synthetic_test",
            map=data.frame(gene=character(),expression_symbol=character(),stable_id=character()))
x <- list(genes=genes,priors=prior,cohorts=setNames(rep(list(cohort),3),genes),iteration=0L)
mb_save(cfg,file.path(work,"smoke_model.rds"));mb_save(x,file.path(work,"input.rds"))
refs <- file.path(work,paste0(genes,"_reference.rds"))
reference <- fit_gene("A",prior,frozen_cohort=cohort,max_iter=5000)
attr(reference,"em_iteration") <- 0L
for(file in refs)mb_save(reference,file)
mb_save(data.frame(index=1:3,gene=genes,reference=refs,reference_md5=unname(tools::md5sum(refs))),file.path(work,"genes.csv"),TRUE)
paths <- list(work=work,code=file.path(bundle,"runtime"))
before <- calls
for(index in 1:3)smoke_fit(paths,index,run_gene=fit_gene)
stopifnot(calls==before+3L,mb_md5(old)==old_md5)
for(index in 1:3) {
  sm <- read.csv(file.path(work,paste0("summary_",index,".csv")),colClasses=c(gene="character"))
  stopifnot(sm$gene==genes[index],sm$validation=="PASS",sm$comparison=="MATCH")
}
before <- calls;smoke_fit(paths,2L,run_gene=fit_gene);stopifnot(calls==before)
changed <- reference;changed$Brain$fit_slide_prior$elbo <- changed$Brain$fit_slide_prior$elbo+.01
stopifnot(smoke_compare(changed,reference,prior)$comparison=="REVIEW")
changed <- reference;changed$Brain$sample_ids <- "wrong"
stopifnot(inherits(try(smoke_compare(changed,reference,prior),silent=TRUE),"try-error"))
bad <- cfg;bad$packages["susieR"] <- "999.0"
stopifnot(inherits(try(smoke_packages(bad,work),silent=TRUE),"try-error"),file.exists(file.path(work,"PACKAGE_ERROR.txt")))
# Exercise the complete setup path with real files/receipts and slider kernels;
# only the platform-specific access probe and PLINK executable are mocked here.
project <- file.path(work,"source_project")
branch <- file.path(project,"workflows/slider_prior_informed_em")
dir.create(branch,recursive=TRUE)
stage <- file.path(project,"results_slide_prior_informed_em/iteration_000/batches/batch_001")
dir.create(file.path(stage,"success"),recursive=TRUE)
results <- file.path(project,"results_slide_prior_informed_em/iteration_000/results")
dir.create(results)
cfg$datadir <- file.path(project,"gtex");dir.create(cfg$datadir)
cfg$cohorts <- x$cohorts
inputs <- file.path(cfg$datadir,c("plink2",
  "Homo_sapiens.GRCh38.103.chr.reformatted.collapse_only.gene.gtf.gz",
  "GTEx_Analysis_v8_Annotations_SubjectPhenotypesDS.txt.gz",
  "GTEx_Analysis_v8_Annotations_SampleAttributesDS.txt.gz",
  "GTEx_Analysis_2017-06-05_v8_RNASeQCv1.1.9_gene_reads.gct.gz",
  paste0("GTEx_Analysis_2017-06-05_v8_WholeGenomeSeq_866Indiv",c(".bed",".bim",".fam"))))
for(file in inputs)writeBin(as.raw(1),file)
x$stage <- 1L;x$batch <- 1L;x$result_dir <- results
mb_save(x,file.path(stage,"input.rds"))
mb_save(data.frame(stage=1L,iteration=0L,batch=1L,phase="minibatch",
  directory="../../results_slide_prior_informed_em/iteration_000/batches/batch_001"),file.path(branch,"stages.csv"),TRUE)
for(gene in genes) {
  target <- file.path(results,paste0(gene,".rds"));mb_save(reference,target)
  receipt <- data.frame(gene=gene,stage=1L,input_md5=mb_md5(file.path(stage,"input.rds")),
    result_md5=mb_md5(target),result_path=target,summary_md5="placeholder",n_fits=1L)
  mb_save(receipt,file.path(stage,"success",paste0(gene,".csv")),TRUE)
}
setup_work <- file.path(work,"prepared");dir.create(setup_work)
mb_save(cfg,file.path(setup_work,"model.rds"))
original_files <- list.files(project,recursive=TRUE,full.names=TRUE)
original_hashes <- tools::md5sum(original_files)
e <- new.env(parent=globalenv())
e$file.access <- function(names,mode)rep(0L,length(names))
e$system2 <- function(command,args,stdout,stderr) {
  stopifnot(command==inputs[1],args=="--version")
  writeLines("mocked PLINK version invocation",stdout);0L
}
setup_test <- smoke_setup;environment(setup_test) <- e
setup_paths <- smoke_paths(bundle,setup_work,branch)
setup_test(setup_paths)
stopifnot(file.exists(file.path(setup_work,"ENVIRONMENT_PASS.txt")),
  nrow(read.csv(file.path(setup_work,"genes.csv")))==3,
  identical(tools::md5sum(original_files),original_hashes))
cat("PASS: synthetic cold/warm kernels; deterministic three-gene selection; three isolated real-slider\n",
    "cold replays; gene T preservation; convergence/count checks; matching and differing reference\n",
    "comparisons; no duplicate fits; mismatched package failure; full setup with mocked PLINK;\n",
    "reference files and active sentinel unchanged.\n",sep="")
