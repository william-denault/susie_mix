args <- commandArgs(TRUE)
bundle <- normalizePath(if(length(args))args[1]else"experiments/slider_l1_initialization/dist/slider_l1_susie_native_midway3_2026-11-19",winslash="/",mustWork=TRUE)
invisible(loadNamespace("data.table"))
source(file.path(bundle,"scan_core.R"));source(file.path(bundle,"prepare.R"));source(file.path(bundle,"report.R"))
reject <- function(expr)stopifnot(inherits(tryCatch({force(expr);NULL},error=identity),"error"))
dir.create("tmp",showWarnings=FALSE)
work <- tempfile("l1_workflow_",tmpdir=normalizePath("tmp",winslash="/"));dir.create(work)
cache <- file.path(work,"cache");root <- file.path(work,"run")
for(d in c(cache,root,file.path(cache,"inputs"),file.path(cache,"inputs/genes"),
  file.path(root,"code"),file.path(root,"inputs"),file.path(root,"genes"),file.path(root,"reports")))dir.create(d)
invisible(file.copy(list.files(bundle,full.names=TRUE)[!dir.exists(list.files(bundle,full.names=TRUE))],file.path(root,"code")))
writeLines("new_l1_config",file.path(root,"CONFIG_SHA256"));writeLines("cache_config",file.path(root,"CACHE_CONFIG_SHA256"))
writeLines(cache,file.path(root,"CACHE_ROOT"))
set.seed(35);n <- 120L;G <- matrix(rbinom(n*8,2,.35),n,8)
colnames(G) <- sprintf("chr1_%d_A_C_b38_C",1:8*100);ids <- sprintf("GTEX-%05d",1:n)
cov <- data.frame(SAMPID=paste0(rep(ids,2),rep(c("-A","-B"),each=n)),
  SUBJID=rep(ids,2),SMTS=rep(c("Tissue_A","Tissue_B"),each=n),
  SEX=rep(1:2,length.out=2*n),total_read_count=rep(1e6,2*n))
saveRDS(cov,file.path(cache,"inputs/covariates.rds"))
genes <- data.frame(index=1:3,gene=c("GENE_A","GENE_B","GENE_C"),
  expression_id=paste0("ENSG",1:3),chromosome=c("1","2","6"),tss=c(1000,2000,32000000),status="ready")
data.table::fwrite(genes,file.path(cache,"inputs/genes.csv"))
for(i in 1:3) {
  count <- round(exp(3+rep(G[,i]+.25*(G[,i]==1),2)+rnorm(2*n,sd=.4))*20)
  saveRDS(list(metadata=genes[i,,drop=FALSE],sample_ids=as.character(cov$SAMPID),count=count),
    file.path(cache,"inputs/genes",sprintf("gene_%06d.rds",i)))
}
ready <- list(config_sha256="cache_config",n_genes=3L,tissues=c("Tissue_A","Tissue_B"),
  datadir=file.path(work,"genotypes"),data_table_version=as.character(packageVersion("data.table")),
  settings=list(min_maf=.05,hwe_threshold=1e-8,min_samples=50L,min_allele_count=5L,
    cis_window=5e5,scaled_beta_variance=.2,delta_grid=ia_grid(),delta_prior=rep(1/17,17)))
saveRDS(ready,file.path(cache,"inputs/READY.rds"))
original_files <- list.files(cache,full.names=TRUE,recursive=TRUE);before <- tools::md5sum(original_files)
prepare_cache(root)
stopifnot(identical(data.table::fread(file.path(root,"inputs/smoke_genes.csv"))$index,1:3))
dir.create(file.path(root,"environment"))
.libPaths(c("tmp/package_restore_source_20261116/library","tmp/slider_prior_impl/library",.libPaths()))
loadNamespace("susieRSlidePrior")
writeLines(dirname(getNamespaceInfo("susieRSlidePrior","path")),file.path(root,"environment/library.path"))
e <- new.env(parent=globalenv());e$commandArgs <- function(...)c("library",root)
sys.source(file.path(bundle,"engine.R"),e)
calls <- list();simulate_oom <- TRUE
e$system2 <- function(command,args,stdout,stderr) {
  mem <- args[match("--memory",args)+1];calls[[length(calls)+1L]] <<- args
  stopifnot(mem%in%c("18432","36864"),args[match("--memory",args)+2]=="require",args[match("--threads",args)+1]=="1")
  if(simulate_oom) {writeLines("Error: Out of memory.",stderr);return(1L)}
  prefix <- gsub('^["\x27]|["\x27]$','',args[match("--out",args)+1])
  raw <- cbind(data.frame(FID=ids,IID=ids,PAT=0,MAT=0,SEX=rep(1:2,length.out=n),PHENOTYPE=-9),as.data.frame(G))
  data.table::fwrite(raw,paste0(prefix,".raw"),sep="\t")
  writeLines(paste("PLINK workspace",mem),paste0(prefix,".log"));writeLines("",stderr);0L
}
Sys.setenv(SCAN_PLINK_MEMORY_MIB="18432",SCAN_JOB_MEMORY_MIB="24576",SLURM_MEM_PER_NODE="24576",SCAN_ATTEMPT="1",SLURM_JOB_ID="test")
reject(e$worker(1L));stopifnot(!file.exists(file.path(root,"genes/gene_000001/DONE.tsv")))
simulate_oom <- FALSE
Sys.setenv(SCAN_PLINK_MEMORY_MIB="36864",SCAN_JOB_MEMORY_MIB="49152",SLURM_MEM_PER_NODE="49152",SCAN_ATTEMPT="2")
e$worker(1L);stopifnot(file.exists(file.path(root,"genes/gene_000001/plink.log")))
Sys.setenv(SCAN_PLINK_MEMORY_MIB="18432",SCAN_JOB_MEMORY_MIB="24576",SLURM_MEM_PER_NODE="24576",SCAN_ATTEMPT="1")
e$worker(2L);e$worker(3L);ncalls <- length(calls);e$worker(1L);stopifnot(length(calls)==ncalls)
Sys.setenv(SCAN_PLINK_MEMORY_MIB="4000");reject(e$scan_plink_memory(file.path(root,"genes/gene_000001")))
Sys.setenv(SCAN_PLINK_MEMORY_MIB="18432",SLURM_MEM_PER_NODE="8192");reject(e$scan_plink_memory(file.path(root,"genes/gene_000001")))
Sys.setenv(SLURM_MEM_PER_NODE="24576")
report <- file.path(root,"reports/smoke");dir.create(report);dir.create(file.path(report,"inputs"))
file.copy(file.path(root,"inputs/READY.rds"),file.path(report,"inputs/READY.rds"))
file.copy(file.path(root,"inputs/smoke_genes.csv"),file.path(report,"inputs/genes.csv"))
data.table::fwrite(data.frame(index=1:3,gene=genes$gene,outcome="completed",reason=""),file.path(report,"gene_outcomes.csv"))
make_report(root,report,"smoke")
validation <- read.delim(file.path(report,"validation.tsv"))
stopifnot(validation$genes==3,validation$failed_genes==0,validation$likelihood_rows==6)
source(file.path(bundle,"likelihood_helpers.R"))
x <- read_l1_likelihoods(file.path(report,"likelihoods"),"Tissue_A",NULL)
stopifnot(nrow(x$log_L)==3,ncol(x$log_L)==17,all(is.finite(x$log_L)),all(x$row_metadata$V>0))
stopifnot(nrow(filter_l1_likelihoods(x,1e-300)$log_L)==0)
stopifnot(identical(unname(tools::md5sum(original_files)),unname(before)))
# A numerical/source failure cannot be published as a successful smoke report.
badroot <- file.path(work,"empty_run");dir.create(badroot)
for(d in c("code","inputs","genes","report","report/inputs"))dir.create(file.path(badroot,d))
for(nm in c("CONFIG_SHA256","CACHE_ROOT","CACHE_CONFIG_SHA256"))file.copy(file.path(root,nm),file.path(badroot,nm))
invisible(file.copy(list.files(file.path(root,"code"),full.names=TRUE),file.path(badroot,"code")))
for(nm in c("READY.rds","genes.csv")) {
  file.copy(file.path(root,"inputs",nm),file.path(badroot,"inputs",nm))
  file.copy(file.path(root,"inputs",nm),file.path(badroot,"report/inputs",nm))
}
data.table::fwrite(data.frame(index=1:3,gene=genes$gene,outcome="failed",reason="FAILED"),file.path(badroot,"report/gene_outcomes.csv"))
reject(make_report(badroot,file.path(badroot,"report"),"smoke"))
stopifnot(!file.exists(file.path(badroot,"report/validation.tsv")))
# Check the shipped smoke validator against the actual native fit outputs.
source(file.path(bundle,"check_smoke.R"));check_native_smoke(root)
stopifnot(all(x$row_metadata$fit_method=="susie_slider_L1_EM"),all(x$row_metadata$fit_converged))
# A row from the old optimizer must never pass the new report's checks.
gene_file <- file.path(root,"genes/gene_000001/gene_likelihoods.rds")
receipt_file <- file.path(root,"genes/gene_000001/DONE.tsv")
original_gene <- readBin(gene_file,"raw",n=file.info(gene_file)$size)
original_receipt <- readBin(receipt_file,"raw",n=file.info(receipt_file)$size)
bad <- readRDS(gene_file);bad$fit_method <- "legacy_L1_direct_ML";saveRDS(bad,gene_file)
rc <- read.delim(receipt_file);rc$likelihood_md5 <- ia_md5(gene_file)
write.table(rc,receipt_file,sep="\t",quote=FALSE,row.names=FALSE)
reject(make_report(root,report,"smoke"))
writeBin(original_gene,gene_file);writeBin(original_receipt,receipt_file)
# A legacy completed tissue checkpoint is also rejected on attempted reuse.
cpfile <- file.path(root,"genes/gene_000001/checkpoint.rds")
original_cp <- readBin(cpfile,"raw",n=file.info(cpfile)$size)
cp <- readRDS(cpfile);cp$tissues[[1]]$summary$fit_method <- "legacy_L1_direct_ML"
saveRDS(cp,cpfile);reject(e$worker(1L));writeBin(original_cp,cpfile)

# Exercise the optional downstream mixsqp analysis on the exported matrices.
source(file.path(bundle,"fit_mixsqp.R"))
fit <- fit_l1_prior(file.path(report,"likelihoods"),outdir=file.path(work,"mixsqp"))
fit_null <- fit_l1_prior(file.path(report,"likelihoods"),include_null=TRUE,outdir=file.path(work,"mixsqp_null"))
stopifnot(all(fit$diagnostics$accepted),all(fit_null$diagnostics$accepted),
  max(abs(aggregate(weight~tissue,fit$weights,sum)$weight-1))<1e-8)
cat("PASS: cached-expression end-to-end three-gene smoke; memory retry; checkpoints; six 17-column gene rows; empty report rejection; p-value filtering; ordinary and null-augmented mixsqp.\n")
cat("Fixture:",root,"\n")
