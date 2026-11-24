args <- commandArgs(TRUE)
if(length(args)<2L)stop("Expected action and run directory")
mode <- args[1];root <- normalizePath(args[2],winslash="/",mustWork=TRUE)
source(file.path(root,"code/scan_core.R"),local=TRUE)
source(file.path(root,"code/l1_core.R"),local=TRUE)
repair_code <- file.path(root,"code")
source(file.path(repair_code,"load_slider.R"),local=TRUE)
load_slider(root,repair_code)
source(file.path(repair_code,"susie_fit.R"),local=TRUE)
if(!requireNamespace("data.table",quietly=TRUE))stop("R module must provide data.table")
data.table::setDTthreads(1L)
fingerprint <- readLines(file.path(root,"CONFIG_SHA256"),warn=FALSE)
cache_root <- readLines(file.path(root,"CACHE_ROOT"),warn=FALSE)
cache_fingerprint <- readLines(file.path(root,"CACHE_CONFIG_SHA256"),warn=FALSE)
source(file.path(root,"code/resource.R"),local=TRUE)
settings <- list(min_maf=.05,hwe_threshold=1e-8,min_samples=50L,min_allele_count=5L,
                 cis_window=5e5,scaled_beta_variance=.2,delta_grid=ia_grid(),delta_prior=rep(1/17,17))

worker <- function(index) {
  ready <- readRDS(file.path(cache_root,"inputs/READY.rds"))
  if(!identical(ready$config_sha256,cache_fingerprint)||as.character(packageVersion("data.table"))!=ready$data_table_version)stop("Run or R module changed")
  input_path <- file.path(cache_root,"inputs/genes",sprintf("gene_%06d.rds",index))
  input <- readRDS(input_path);meta <- input$metadata;gene <- meta$gene
  directory <- file.path(root,"genes",sprintf("gene_%06d",index));dir.create(directory,recursive=TRUE,showWarnings=FALSE)
  output <- list();audits <- list();input_md5 <- ia_md5(input_path)
  checkpoint_path <- file.path(directory,"checkpoint.rds")
  checkpoint <- if(file.exists(checkpoint_path))readRDS(checkpoint_path)else
    list(config_sha256=fingerprint,input_md5=input_md5,tissues=list())
  if(!identical(checkpoint$config_sha256,fingerprint)||checkpoint$input_md5!=input_md5)stop("Wrong gene checkpoint")
  geno <- NULL;global_qc <- NULL
  if(meta$status=="ready"&&length(checkpoint$tissues)<length(ready$tissues)) {
    temp <- Sys.getenv("SLURM_TMPDIR",tempdir());dir.create(temp,recursive=TRUE,showWarnings=FALSE)
    prefix <- tempfile(paste0("init_gene_",index,"_"),tmpdir=temp)
    on.exit({
      if(file.exists(paste0(prefix,".log")))file.copy(paste0(prefix,".log"),file.path(directory,"plink.log"),overwrite=TRUE)
      unlink(Sys.glob(paste0(prefix,".*")))
    },add=TRUE)
    datadir <- ready$datadir
    plink_memory <- scan_plink_memory(directory)
    call <- c("--bfile",shQuote(file.path(datadir,"GTEx_Analysis_2017-06-05_v8_WholeGenomeSeq_866Indiv")),
      "--chr",shQuote(as.character(meta$chromosome)),"--from-bp",format(max(0,meta$tss-settings$cis_window),scientific=FALSE),
      "--to-bp",format(meta$tss+settings$cis_window,scientific=FALSE),"--snps-only","--max-alleles","2",
      "--rm-dup","exclude-all","--threads","1","--memory",as.character(plink_memory),"require","--maf","0","--recode","A","--out",shQuote(prefix))
    code <- system2(file.path(datadir,"plink2"),call,stdout=file.path(directory,"plink.out"),stderr=file.path(directory,"plink.err"))
    if(code!=0L||!file.exists(paste0(prefix,".raw")))stop("PLINK extraction failed; see gene plink.err/out")
    raw <- data.table::fread(paste0(prefix,".raw"),header=TRUE,showProgress=FALSE)
    if(anyDuplicated(raw$IID))stop("Duplicate genotype IID")
    G <- as.matrix(raw[,-(1:6),with=FALSE]);storage.mode(G) <- "double";rownames(G) <- as.character(raw$IID)
    rm(raw)
    qc <- ia_qc(G,settings$min_maf,settings$hwe_threshold);geno <- qc$X;global_qc <- qc$retained
    checkpoint$genotype_qc <- list(n_extracted=nrow(qc$audit),n_complete=sum(qc$audit$complete),
      n_retained=ncol(geno),n_flipped=sum(qc$audit$flipped_to_minor))
    rm(G,qc)
    cov <- readRDS(file.path(cache_root,"inputs/covariates.rds"))
    stopifnot(identical(as.character(cov$SAMPID),input$sample_ids))
    cov$count <- input$count
  }
  for(i in seq_along(ready$tissues)) {
    tissue <- ready$tissues[i]
    if(!is.null(checkpoint$tissues[[tissue]])) {
      saved <- checkpoint$tissues[[tissue]]
      if(saved$tissue!=tissue||nrow(saved$summary)!=1L)stop("Wrong tissue checkpoint")
      if(saved$summary$status=="ok" &&
         (!identical(saved$summary$fit_method,"susie_slider_L1_EM")||!isTRUE(saved$summary$fit_converged)))
        stop("Non-SuSiE or unconverged checkpoint cannot be reused")
      output[[i]] <- saved$summary;audits[[i]] <- saved$audit;next
    }
    status <- meta$status;n <- NA_integer_;result <- NULL;ids <- character();n_tested <- 0L
    if(meta$status=="ready") {
      if(!ncol(geno))status <- "no_snps_after_global_qc"
      else {
        pheno <- ia_pheno(cov[cov$SMTS==tissue,,drop=FALSE],rownames(geno),settings$min_samples)
        status <- pheno$status;n <- pheno$n
        if(status=="ok") {
          ids <- pheno$ids;X <- geno[ids,,drop=FALSE]
          sx <- colSums(X);xx <- colSums(X*X)-sx*sx/nrow(X)
          keep <- sx>=settings$min_allele_count&xx>0
          X <- X[,keep,drop=FALSE];n_tested <- ncol(X)
          if(!n_tested)status <- "no_snps_after_tissue_qc"
          else {
            retry_path <- file.path(directory,sprintf("susie_retry_tissue_%03d.rds",i))
            warm <- NULL
            if(file.exists(retry_path)) {
              saved_retry <- readRDS(retry_path)
              if(!identical(saved_retry$config_sha256,fingerprint)||!identical(saved_retry$sample_ids,ids)||
                 !identical(saved_retry$snps,colnames(X)))stop("Warm retry samples/SNPs changed")
              warm <- saved_retry$fit
            }
            result <- tryCatch(l1_scan(X,pheno$y,model_init=warm),l1_susie_failure=function(e) {
              ia_save(list(config_sha256=fingerprint,sample_ids=ids,snps=colnames(X),fit=e$fit),retry_path)
              stop(e)
            })
          }
        }
      }
    }
    summary <- if(!is.null(result)) {
      x <- result$row;x$gene <- gene;x$tissue <- tissue;x$status <- "ok";x
    }else l1_placeholder(gene,tissue,status,n)
    summary$gene_index <- index;summary$expression_id <- meta$expression_id
    summary$chromosome <- meta$chromosome;summary$tss <- meta$tss;summary$n_snps <- n_tested
    audit <- data.frame(gene_index=index,gene=gene,tissue=tissue,status=status,n=n,n_snps=n_tested)
    saved <- list(gene=gene,tissue=tissue,sample_ids=ids,summary=summary,audit=audit,
                  nuisance_runs=if(is.null(result))NULL else result$nuisance_runs,
                  fit_diagnostics=if(is.null(result))NULL else result$fit_diagnostics)
    checkpoint$tissues[[tissue]] <- saved;ia_save(checkpoint,checkpoint_path)
    output[[i]] <- summary;audits[[i]] <- audit
    cat(gene,tissue,status,n_tested,"SNPs averaged in L=1\n");flush.console()
  }
  summary <- data.table::rbindlist(output,fill=TRUE);audit <- data.table::rbindlist(audits,fill=TRUE)
  ia_save(summary,file.path(directory,"gene_likelihoods.rds"))
  ia_csv(audit,file.path(directory,"tissue_audit.csv"))
  ia_csv(data.frame(index=index,gene=gene,fit_method="susie_slider_L1_EM",config_sha256=fingerprint,n_rows=nrow(summary),
    n_tested_tissues=sum(audit$status=="ok"),n_skipped_tissues=sum(audit$status!="ok"),
    likelihood_md5=ia_md5(file.path(directory,"gene_likelihoods.rds")),
    audit_md5=ia_md5(file.path(directory,"tissue_audit.csv"))),file.path(directory,"DONE.tsv"),sep="\t")
}
if(mode=="worker") worker(as.integer(args[3])) else if(mode!="library")
  stop("Only cached-expression workers are supported; expression setup is disabled")
