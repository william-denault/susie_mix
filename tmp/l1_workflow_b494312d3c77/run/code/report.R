make_report <- function(root,report_root,scope) {
  if(!scope%in%c("smoke","full"))stop("Invalid report scope")
  source(file.path(root,"code/scan_core.R"),local=TRUE)
  source(file.path(root,"code/l1_core.R"),local=TRUE)
  cache <- readLines(file.path(root,"CACHE_ROOT"),warn=FALSE)
  fingerprint <- readLines(file.path(root,"CONFIG_SHA256"),warn=FALSE)
  ready <- readRDS(file.path(root,"inputs/READY.rds"))
  genes <- as.data.frame(data.table::fread(file.path(report_root,"inputs/genes.csv")))
  outcomes <- as.data.frame(data.table::fread(file.path(report_root,"gene_outcomes.csv")))
  if(!identical(genes$index,outcomes$index)||!identical(genes$gene,outcomes$gene))stop("Outcome manifest mismatch")
  tables <- audits <- list()
  for(i in seq_len(nrow(genes))) {
    row <- outcomes[i,];directory <- file.path(root,"genes",sprintf("gene_%06d",row$index))
    if(row$outcome=="completed") {
      receipt <- read.delim(file.path(directory,"DONE.tsv"))
      if(nrow(receipt)!=1||receipt$index!=row$index||receipt$config_sha256!=fingerprint||
         ia_md5(file.path(directory,"gene_likelihoods.rds"))!=receipt$likelihood_md5||
         ia_md5(file.path(directory,"tissue_audit.csv"))!=receipt$audit_md5)stop("Invalid gene receipt")
      d <- as.data.frame(readRDS(file.path(directory,"gene_likelihoods.rds")))
      audit <- as.data.frame(data.table::fread(file.path(directory,"tissue_audit.csv")))
    } else if(row$outcome=="failed") {
      cpfile <- file.path(directory,"checkpoint.rds")
      cp <- if(file.exists(cpfile))readRDS(cpfile)else NULL
      if(!is.null(cp)&&(!identical(cp$config_sha256,fingerprint)||
        cp$input_md5!=ia_md5(file.path(cache,"inputs/genes",sprintf("gene_%06d.rds",row$index)))))stop("Wrong partial checkpoint")
      d <- as.data.frame(data.table::rbindlist(lapply(ready$tissues,function(t) {
        saved <- cp$tissues[[t]]
        if(!is.null(saved))saved$summary else l1_placeholder(row$gene,t,paste0("gene_job_failed:",row$reason))
      }),fill=TRUE));d$gene_index <- row$index
      audit <- d[,c("gene_index","gene","tissue","status","n"),drop=FALSE]
    } else stop("Unknown gene outcome")
    if(nrow(d)!=length(ready$tissues)||any(d$gene!=row$gene)||
       !setequal(d$tissue,ready$tissues)||anyDuplicated(d$tissue))stop("Incomplete gene/tissue records")
    d$gene_job_outcome <- row$outcome;audit$gene_job_outcome <- row$outcome
    tables[[i]] <- d;audits[[i]] <- audit
  }
  d <- as.data.frame(data.table::rbindlist(tables,fill=TRUE));d <- d[order(d$tissue,d$gene),,drop=FALSE]
  if(anyDuplicated(d[c("gene","tissue")]))stop("Duplicate matrix rows")
  ok <- d$status=="ok"
  if(!any(ok))stop("FAILED_NO_ESTIMATES: no usable L1 likelihoods")
  required <- c("fit_method","fit_converged","fit_niter","fit_elbo")
  if(!all(required%in%names(d))||anyNA(d[ok,required])||
     any(d$fit_method[ok]!="susie_slider_L1_EM")||any(!d$fit_converged[ok])||
     any(!is.finite(d$fit_niter[ok]))||any(d$fit_niter[ok]<1)||any(!is.finite(d$fit_elbo[ok])))
    stop("Non-SuSiE or unconverged results cannot enter the native likelihood matrices")
  numeric_fields <- c("n","n_snps","sigma2","V","log_null","min_p_additive",
                      l1_columns("log_BF_"),l1_columns("log_L_"),l1_columns("delta_prob_"))
  if(any(!is.finite(as.matrix(d[ok,numeric_fields])))||any(d$n[ok]<50)||
     any(d$n_snps[ok]<1)||any(d$sigma2[ok]<=0)||any(d$V[ok]<0)||
     any(d$min_p_additive[ok]<0|d$min_p_additive[ok]>1))stop("Invalid fitted L1 values")
  logBF <- as.matrix(d[ok,l1_columns("log_BF_"),drop=FALSE])
  logL <- as.matrix(d[ok,l1_columns("log_L_"),drop=FALSE])
  pp <- as.matrix(d[ok,l1_columns("delta_prob_"),drop=FALSE])
  if(any(abs(rowSums(pp)-1)>1e-9)||any(abs(logL-sweep(logBF,1,d$log_null[ok],"+"))>1e-8))stop("Likelihood identity failed")
  expected_pp <- exp(logBF-apply(logBF,1,l1_lse))
  if(max(abs(pp-expected_pp))>1e-9)stop("Uniform-posterior reconstruction failed")
  checks <- data.frame(index=genes$index,gene=genes$gene,
    valid_gene_tissue_rows=vapply(genes$gene,function(g)sum(d$gene==g&ok),integer(1)))
  if(scope=="smoke"&&(nrow(checks)!=3L||any(checks$valid_gene_tissue_rows<1L)||any(outcomes$outcome!="completed")))
    stop("SMOKE_FAILED: require three completed genes with usable likelihoods")
  dir.create(file.path(report_root,"summary"),showWarnings=FALSE)
  ia_save(d,file.path(report_root,"summary/gene_summary.rds"))
  metadata_columns <- setdiff(names(d),unlist(lapply(c("log_BF_","log_L_","delta_prob_"),l1_columns)))
  ia_csv(d[metadata_columns],file.path(report_root,"summary/gene_summary.csv"))
  ia_csv(data.table::rbindlist(audits,fill=TRUE),file.path(report_root,"summary/tissue_audit.csv"))
  ia_csv(checks,file.path(report_root,"gene_validation.csv"))
  destination <- file.path(report_root,"likelihoods");dir.create(destination);dir.create(file.path(destination,"tissues"))
  index <- list();tissues <- sort(ready$tissues)
  for(k in seq_along(tissues)) {
    t <- tissues[k];z <- d[d$tissue==t&ok,,drop=FALSE]
    row_meta <- z[metadata_columns];row_meta$row_id <- paste(z$gene,z$tissue,sep="::")
    log_L <- as.matrix(z[l1_columns("log_L_")]);log_BF <- as.matrix(z[l1_columns("log_BF_")])
    dimnames(log_L) <- dimnames(log_BF) <- list(row_meta$row_id,sprintf("delta_%+.3f",l1_grid()))
    scale <- if(nrow(z))apply(log_L,1,max)else numeric()
    L <- exp(sweep(log_L,1,scale,"-"))
    x <- list(tissue=t,delta_grid=l1_grid(),log_L=log_L,log_BF=log_BF,L=L,
      log_scale=scale,log_null=z$log_null,row_metadata=row_meta,
      model=list(L=1L,snp_prior="uniform over QC-passing SNPs",variance_fit="susieRSlidePrior::susie L=1, estimate_prior_method=EM, residual/effect variances estimated to convergence then frozen for all 17 columns",
        orientation="globally minor allele",association_filter="none",likelihood="SNP-prior averaged, beta-integrated Gaussian likelihood"))
    file <- sprintf("tissues/tissue_%03d.rds",k);ia_save(x,file.path(destination,file))
    index[[k]] <- data.frame(tissue=t,n_rows=nrow(z),n_unavailable=sum(d$tissue==t&!ok),
      n_null_variance=sum(z$V==0),n_positive_variance=sum(z$V>0),rds=file)
  }
  ia_csv(do.call(rbind,index),file.path(destination,"tissue_index.csv"))
  ia_csv(data.frame(delta=l1_grid(),column=sprintf("delta_%+.3f",l1_grid())),file.path(destination,"delta_grid.csv"))
  file.copy(file.path(root,"code/likelihood_helpers.R"),file.path(destination,"likelihood_helpers.R"))
  write.table(data.frame(scope=scope,genes=nrow(genes),valid_gene_tissue_rows=sum(ok),
    likelihood_rows=sum(ok),unavailable_rows=sum(!ok),null_variance_rows=sum(d$V[ok]==0),
    failed_genes=sum(outcomes$outcome=="failed"),susie_converged_rows=sum(ok)),file.path(report_root,"validation.tsv"),
    sep="\t",row.names=FALSE,quote=FALSE)
  cat("Validated",scope,":",sum(ok),"gene-level likelihood rows,",sum(d$V[ok]==0),"with V=0.\n")
}
if(sys.nframe()==0L) {
  a <- commandArgs(TRUE);if(length(a)!=3L)stop("Expected run root, report root and scope")
  make_report(a[1],a[2],a[3])
}
