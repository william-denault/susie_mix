  for(i in seq_along(ready$tissues)) {
    tissue <- ready$tissues[i]
    if(!is.null(checkpoint$tissues[[tissue]])) {
      saved <- checkpoint$tissues[[tissue]]
      if(saved$tissue!=tissue||nrow(saved$summary)!=1L)stop("Wrong tissue checkpoint")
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
          else result <- l1_scan(X,pheno$y)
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
                  nuisance_runs=if(is.null(result))NULL else result$nuisance_runs)
    checkpoint$tissues[[tissue]] <- saved;ia_save(checkpoint,checkpoint_path)
    output[[i]] <- summary;audits[[i]] <- audit
    cat(gene,tissue,status,n_tested,"SNPs averaged in L=1\n");flush.console()
  }
  summary <- data.table::rbindlist(output,fill=TRUE);audit <- data.table::rbindlist(audits,fill=TRUE)
  ia_save(summary,file.path(directory,"gene_likelihoods.rds"))
  ia_csv(audit,file.path(directory,"tissue_audit.csv"))
  ia_csv(data.frame(index=index,gene=gene,config_sha256=fingerprint,n_rows=nrow(summary),
    n_tested_tissues=sum(audit$status=="ok"),n_skipped_tissues=sum(audit$status!="ok"),
    likelihood_md5=ia_md5(file.path(directory,"gene_likelihoods.rds")),
    audit_md5=ia_md5(file.path(directory,"tissue_audit.csv"))),file.path(directory,"DONE.tsv"),sep="\t")
}
if(mode=="worker") worker(as.integer(args[3])) else if(mode!="library")
  stop("Only cached-expression workers are supported; expression setup is disabled")
