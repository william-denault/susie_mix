export_slider_likelihoods <- function(source_root,destination,helper_path) {
  source(helper_path,local=TRUE)
  if(!requireNamespace("data.table",quietly=TRUE))stop("data.table is required")
  data.table::setDTthreads(1L)
  summary <- file.path(source_root,"summary")
  details <- as.data.frame(readRDS(file.path(summary,"lead_snps_details.rds")))
  six <- as.data.frame(readRDS(file.path(summary,"lead_snps_all.rds")))
  primary <- c("gene","tissue","lead_type","p_additive","lBF_slider","posterior_mean_slider")
  if(!identical(names(six),primary) || !isTRUE(all.equal(six,details[primary],check.attributes=FALSE)))
    stop("Original six-column and detailed summaries disagree")
  if(anyNA(details[c("gene","tissue","lead_type","status")]) ||
     any(!details$lead_type%in%c("add","slider")) ||
     anyDuplicated(details[c("gene","tissue","lead_type")]))stop("Invalid lead table identities")
  ready <- readRDS(file.path(source_root,"inputs/READY.rds"))
  tissues <- sort(as.character(ready$tissues))
  if(!setequal(unique(details$tissue),tissues))stop("Unexpected tissues in final table")
  manifest <- data.table::fread(file.path(source_root,"inputs/genes.csv"),colClasses=c(index="integer",gene="character"))
  if(nrow(details)!=2L*nrow(manifest)*length(tissues) || !setequal(unique(details$gene),manifest$gene))
    stop("Incomplete final lead table")
  dir.create(destination,recursive=TRUE,showWarnings=FALSE)
  csv_gz <- function(x,path) {
    con <- gzfile(path,"wt");on.exit(close(con));write.csv(x,con,row.names=FALSE,na="NA")
  }
  for(name in c("lead_snps_all.rds","lead_snps_all.csv.gz"))
    if(!file.copy(file.path(summary,name),file.path(destination,name),overwrite=FALSE))stop("Cannot copy unchanged summary")
  write.csv(data.frame(column=sprintf("delta_%+.3f",slider_delta_grid()),delta=slider_delta_grid()),
            file.path(destination,"delta_grid.csv"),row.names=FALSE)
  excluded <- details[details$status!="ok",intersect(c(primary,"snp","status","gene_job_outcome","n"),names(details)),drop=FALSE]
  csv_gz(excluded,file.path(destination,"unavailable_records.csv.gz"))
  index <- list();total <- 0L
  for(k in seq_along(tissues)) {
    folder <- sprintf("tissues/tissue_%03d",k)
    dir.create(file.path(destination,folder),recursive=TRUE,showWarnings=FALSE)
    for(type in c("add","slider")) {
      all_rows <- details[details$tissue==tissues[k]&details$lead_type==type,,drop=FALSE]
      if(nrow(all_rows)!=nrow(manifest)||!setequal(all_rows$gene,manifest$gene))stop("Missing gene/tissue/lead rows")
      selected <- all_rows[all_rows$status=="ok",,drop=FALSE]
      selected <- selected[order(selected$gene,method="radix"),,drop=FALSE]
      # Empty tissues still get a well-formed 0 x 17 matrix, even if all fits skipped.
      required <- c("snp","n","sigma2_null","beta_prior_variance","lBF_slider","log_bf_add",
                    "posterior_mean_slider","p_additive",sprintf("delta_prob_%02d",1:17))
      if(!nrow(selected))for(nm in setdiff(required,names(selected)))selected[[nm]] <- numeric()
      x <- recover_slider_likelihoods(selected);x$tissue <- tissues[k];x$lead_type <- type
      rds <- paste0(folder,"/",type,".rds")
      saveRDS(x,file.path(destination,rds),compress="gzip")
      csv <- paste0(folder,"/",type,"_log_likelihood.csv.gz")
      meta <- x$row_metadata[,setdiff(names(x$row_metadata),sprintf("delta_prob_%02d",1:17)),drop=FALSE]
      csv_gz(cbind(meta,as.data.frame(x$log_L,check.names=FALSE)),file.path(destination,csv))
      index[[length(index)+1L]] <- data.frame(tissue=tissues[k],lead_type=type,n_rows=nrow(selected),
        n_unavailable=nrow(all_rows)-nrow(selected),rds=rds,log_likelihood_csv=csv)
      total <- total+nrow(selected)
      cat(tissues[k],type,":",nrow(selected),"likelihood rows\n");flush.console()
    }
  }
  write.csv(do.call(rbind,index),file.path(destination,"tissue_index.csv"),row.names=FALSE)
  write.table(data.frame(genes=nrow(manifest),tissues=length(tissues),matrix_rows=total,
    unavailable_rows=nrow(excluded),association_filter="none"),file.path(destination,"export_counts.tsv"),
    row.names=FALSE,sep="\t",quote=FALSE)
  file.copy(helper_path,file.path(destination,"likelihood_helpers.R"),overwrite=FALSE)
  writeLines(c("Likelihood matrices for the unchanged 2026-11-17 scan.",
    "The original six-column summary is copied byte-for-byte. No association filtering was applied.",
    "tissue_index.csv maps exact tissue names and lead types to RDS and CSV files.",
    "log_L: full Gaussian beta-integrated log likelihood at each slider, using frozen variance estimates.",
    "L: row-scaled likelihood; log_L = log(L) + log_scale. Use log_L with mixsqp(log=TRUE).",
    "RDS row_metadata is aligned to matrix rows; delta_grid gives columns from -1 to +1.",
    "Only unavailable/failed-QC rows are omitted from matrices; they remain in the six-column summary and unavailable_records.csv.gz.",
    "Filtering helper: read_slider_likelihoods(results, tissue, lead_type='add', p_cutoff=1e-6).",
    "lead_type='slider' uses that lead SNP's own additive p-value. NULL keeps all available rows.",
    "Likelihoods reuse sigma2=var(y), V=0.2*var(y), uniform 17-point prior; no nuisance parameters are re-estimated.",
    "These selected-eQTL likelihoods do not adjust for lead selection and should not be interpreted as an unbiased genome-wide causal-slider distribution."),
    file.path(destination,"README.txt"))
  invisible(total)
}
if(sys.nframe()==0L) {
  a <- commandArgs(TRUE);if(length(a)!=3L)stop("Expected source root, output directory, helper path")
  export_slider_likelihoods(a[1],a[2],a[3])
}
