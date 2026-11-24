a <- commandArgs(TRUE)
bundle <- normalizePath(if(length(a))a[1]else"output/slider_initialization_memory_fix_midway3_2026-11-18",winslash="/",mustWork=TRUE)
invisible(loadNamespace("data.table"))
source(file.path(bundle,"scan_core.R"));source(file.path(bundle,"prepare.R"));source(file.path(bundle,"report.R"))
reject <- function(expr)stopifnot(inherits(tryCatch({force(expr);NULL},error=identity),"error"))
fixture <- "tmp/initialization_fixture_55c6c98ab5"
dir.create("tmp",showWarnings=FALSE)
work <- tempfile("memory_repair_",tmpdir=normalizePath("tmp",winslash="/"));dir.create(work)
cache <- file.path(work,"cache");root <- file.path(work,"repair")
for(d in c(cache,root,file.path(cache,"inputs"),file.path(cache,"inputs/genes"),
  file.path(root,"code"),file.path(root,"inputs"),file.path(root,"genes"),file.path(root,"reports")))dir.create(d)
invisible(file.copy(list.files(file.path(fixture,"inputs"),full.names=TRUE),file.path(cache,"inputs"),recursive=TRUE))
invisible(file.copy(list.files(bundle,full.names=TRUE)[!dir.exists(list.files(bundle,full.names=TRUE))],file.path(root,"code")))
writeLines("repair_fingerprint",file.path(root,"CONFIG_SHA256"))
writeLines("cache_fingerprint",file.path(root,"CACHE_CONFIG_SHA256"));writeLines(cache,file.path(root,"CACHE_ROOT"))
ready <- readRDS(file.path(cache,"inputs/READY.rds"));ready$config_sha256 <- "cache_fingerprint";ready$n_genes <- 3L
saveRDS(ready,file.path(cache,"inputs/READY.rds"))
genes <- as.data.frame(data.table::fread(file.path(cache,"inputs/genes.csv")))
genes <- rbind(genes,genes[1,]);genes$index <- 1:3;genes$gene <- c("GENE_A","GENE_B","GENE_C");genes$chromosome[3] <- "6"
data.table::fwrite(genes,file.path(cache,"inputs/genes.csv"))
first <- readRDS(file.path(cache,"inputs/genes/gene_000001.rds"))
for(i in 1:3) { input <- first;input$metadata <- genes[i,,drop=FALSE];saveRDS(input,file.path(cache,"inputs/genes",sprintf("gene_%06d.rds",i))) }
original_files <- list.files(cache,full.names=TRUE,recursive=TRUE);before <- tools::md5sum(original_files)
prepare_cache(root)
selected <- data.table::fread(file.path(root,"inputs/smoke_genes.csv"));stopifnot(identical(selected$index,1:3))
e <- new.env(parent=globalenv());e$commandArgs <- function(...)c("library",root)
sys.source(file.path(bundle,"engine.R"),e)
set.seed(35);n <- 120L;G <- matrix(rbinom(n*8,2,.35),n,8)
colnames(G) <- sprintf("chr1_%d_A_C_b38_C",1:8*100);ids <- sprintf("GTEX-%05d",1:n)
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
reject(e$worker(1L))
stopifnot(!file.exists(file.path(root,"genes/gene_000001/DONE.tsv")))
simulate_oom <- FALSE
Sys.setenv(SCAN_PLINK_MEMORY_MIB="36864",SCAN_JOB_MEMORY_MIB="49152",SLURM_MEM_PER_NODE="49152",SCAN_ATTEMPT="2")
e$worker(1L)
stopifnot(file.exists(file.path(root,"genes/gene_000001/plink.log")))
Sys.setenv(SCAN_PLINK_MEMORY_MIB="18432",SCAN_JOB_MEMORY_MIB="24576",SLURM_MEM_PER_NODE="24576",SCAN_ATTEMPT="1")
e$worker(2L);e$worker(3L)
ncalls <- length(calls);e$worker(1L);stopifnot(length(calls)==ncalls)
Sys.setenv(SCAN_PLINK_MEMORY_MIB="4000");reject(e$scan_plink_memory(file.path(root,"genes/gene_000001")))
Sys.setenv(SCAN_PLINK_MEMORY_MIB="18432",SLURM_MEM_PER_NODE="8192");reject(e$scan_plink_memory(file.path(root,"genes/gene_000001")))
Sys.setenv(SLURM_MEM_PER_NODE="24576")
report <- file.path(root,"reports/smoke");dir.create(report);dir.create(file.path(report,"inputs"))
file.copy(file.path(root,"inputs/READY.rds"),file.path(report,"inputs/READY.rds"))
file.copy(file.path(root,"inputs/smoke_genes.csv"),file.path(report,"inputs/genes.csv"))
data.table::fwrite(data.frame(index=1:3,gene=genes$gene,outcome="completed",reason=""),file.path(report,"gene_outcomes.csv"))
make_report(root,report,"smoke")
validation <- read.delim(file.path(report,"validation.tsv"))
stopifnot(validation$genes==3,validation$failed_genes==0,validation$likelihood_rows>0)
source(file.path(bundle,"likelihood_helpers.R"))
matrix <- read_slider_likelihoods(file.path(report,"likelihoods"),"Tissue_A","add",NULL)
stopifnot(nrow(matrix$log_L)==3,ncol(matrix$log_L)==17,all(is.finite(matrix$log_L)))
stopifnot(identical(names(readRDS(file.path(report,"summary/lead_snps_all.rds"))),
  c("gene","tissue","lead_type","p_additive","lBF_slider","posterior_mean_slider")))
stopifnot(identical(unname(tools::md5sum(original_files)),unname(before)))

# The observed all-failed run must produce an explicit failure, never a PASS.
badroot <- file.path(work,"empty_repair");dir.create(badroot)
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
cat("PASS: cached data reused unchanged; 24G/18GiB and 48G/36GiB memory mapping; 4000 MiB and undersized allocations rejected; three gene workers; checkpoint reuse; real association and likelihood smoke report; all-failed report rejected.\n")
cat("Fixture:",root,"\n")
