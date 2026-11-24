aggregate_initialization <- function(root) {
  source(file.path(root,"code/scan_core.R"),local=TRUE)
  ready <- readRDS(file.path(root,"inputs/READY.rds"));fingerprint <- readLines(file.path(root,"CONFIG_SHA256"),warn=FALSE)
  outcomes <- data.table::fread(file.path(root,"gene_outcomes.csv"),colClasses=c(index="integer",gene="character",outcome="character",reason="character"))
  manifest <- data.table::fread(file.path(root,"inputs/genes.csv"),colClasses=c(index="integer",gene="character"))
  if(nrow(outcomes)!=nrow(manifest)||!identical(outcomes$index,manifest$index)||!identical(outcomes$gene,manifest$gene))stop("Incomplete outcome manifest")
  tables <- audits <- vector("list",nrow(outcomes))
  for(i in seq_len(nrow(outcomes))) {
    row <- outcomes[i,];directory <- file.path(root,"genes",sprintf("gene_%06d",row$index))
    if(row$outcome=="completed") {
      receipt <- read.delim(file.path(directory,"DONE.tsv"),stringsAsFactors=FALSE)
      if(nrow(receipt)!=1||receipt$index!=row$index||receipt$config_sha256!=fingerprint||
         ia_md5(file.path(directory,"leads.rds"))!=receipt$leads_md5||ia_md5(file.path(directory,"tissue_audit.csv"))!=receipt$audit_md5)stop("Invalid gene receipt: ",row$gene)
      tables[[i]] <- readRDS(file.path(directory,"leads.rds"))
      audits[[i]] <- data.table::fread(file.path(directory,"tissue_audit.csv"))
    }else if(row$outcome=="failed") {
      checkpoint_path <- file.path(directory,"checkpoint.rds")
      cp <- if(file.exists(checkpoint_path))readRDS(checkpoint_path)else NULL
      if(!is.null(cp)&&(!identical(cp$config_sha256,fingerprint)||cp$input_md5!=ia_md5(file.path(root,"inputs/genes",sprintf("gene_%06d.rds",row$index)))))stop("Wrong partial gene checkpoint")
      tables[[i]] <- data.table::rbindlist(lapply(ready$tissues,function(t) {
        saved <- cp$tissues[[t]]
        if(!is.null(saved))saved$leads else ia_placeholder(row$gene,t,paste0("gene_job_failed:",row$reason))
      }),fill=TRUE)
      tables[[i]]$gene_index <- row$index
      audits[[i]] <- data.table::rbindlist(lapply(ready$tissues,function(t) {
        saved <- cp$tissues[[t]]
        if(!is.null(saved))saved$audit else data.frame(gene_index=row$index,gene=row$gene,tissue=t,status=paste0("gene_job_failed:",row$reason),n=NA_integer_,n_snps_tested=NA_integer_)
      }),fill=TRUE)
    }else stop("Unknown gene outcome")
    if(nrow(tables[[i]])!=2L*length(ready$tissues)||any(tables[[i]]$gene!=row$gene))stop("Incomplete lead rows for gene ",row$gene)
    tables[[i]]$gene_job_outcome <- row$outcome
    audits[[i]]$gene_job_outcome <- row$outcome
  }
  details <- data.table::rbindlist(tables,fill=TRUE)
  old <- c("selection","p_add","log_bf_slider","delta_mean")
  new <- c("lead_type","p_additive","lBF_slider","posterior_mean_slider")
  found <- old%in%names(details);data.table::setnames(details,old=old[found],new=new[found])
  details$lead_type <- ifelse(details$lead_type=="additive_p_lead","add","slider")
  primary <- c("gene","tissue","lead_type","p_additive","lBF_slider","posterior_mean_slider")
  for(n in setdiff(primary,names(details)))details[,(n):=NA_real_]
  data.table::setcolorder(details,c(primary,setdiff(names(details),primary)))
  data.table::setorderv(details,c("gene","tissue","lead_type"))
  duplicate <- duplicated(details[,c("gene","tissue","lead_type"),with=FALSE])
  if(any(duplicate))stop("Duplicate gene/tissue/lead rows")
  ok <- details$status=="ok"
  if(any(ok)&&any(abs(rowSums(details[which(ok),ia_weights(),with=FALSE])-1)>1e-9))stop("Invalid lead posterior")
  summary <- file.path(root,"summary");dir.create(summary,showWarnings=FALSE)
  six <- details[,primary,with=FALSE]
  ia_save(six,file.path(summary,"lead_snps_all.rds"))
  ia_save(details,file.path(summary,"lead_snps_details.rds"))
  gzwrite <- function(x,path) {
    tmp <- paste0(path,".tmp.",Sys.getpid());con <- gzfile(tmp,"wt")
    tryCatch(write.csv(x,con,row.names=FALSE,na="NA"),finally=close(con))
    if(!file.rename(tmp,path))stop("Cannot publish summary CSV")
  }
  gzwrite(six,file.path(summary,"lead_snps_all.csv.gz"));gzwrite(details,file.path(summary,"lead_snps_details.csv.gz"))
  ia_csv(data.table::rbindlist(audits,fill=TRUE),file.path(summary,"tissue_audit.csv"))
  ia_csv(as.data.frame(outcomes),file.path(summary,"gene_outcomes.csv"))
  counts <- as.data.frame(table(status=details$status,lead_type=details$lead_type));ia_csv(counts,file.path(summary,"status_counts.csv"))
  # Compact human-readable preview; the complete tables remain downloadable.
  esc <- function(x) {
    x <- gsub("&","&amp;",as.character(x),fixed=TRUE);x <- gsub("<","&lt;",x,fixed=TRUE);gsub(">","&gt;",x,fixed=TRUE)
  }
  preview <- as.data.frame(head(six[which(ok),],200))
  if(!nrow(preview))preview <- as.data.frame(head(six,200))
  body <- apply(preview,1,function(row)paste0("<tr>",paste0("<td>",esc(row),"</td>",collapse=""),"</tr>"))
  html <- c('<!doctype html><meta charset="utf-8"><title>Lead eQTL slider scan</title>',
    '<style>body{font:15px system-ui;margin:36px;color:#172033}table{border-collapse:collapse;width:100%;font-size:13px}th{background:#eef2f9;text-align:left}td,th{padding:9px;border-bottom:1px solid #dbe1ea}h1{font-size:28px}.note{color:#536176}</style>',
    '<h1>Lead eQTL slider scan</h1>',
    sprintf('<p>%s genes Â· %s tissues Â· %s lead records Â· %s geneâ€“tissue pairs tested.</p>',nrow(outcomes),length(ready$tissues),nrow(details),sum(ok)/2),
    '<p>No association p-value or Bayes-factor filtering was applied. add = smallest additive p-value; slider = largest univariate slider log Bayes factor.</p>',
    '<p><a href="lead_snps_all.csv.gz">Complete six-column CSV</a> Â· <a href="lead_snps_details.csv.gz">SNP IDs and full lead posteriors</a> Â· <a href="tissue_audit.csv">QC and failure audit</a> Â· <a href="plots_unfiltered/slider_distributions.pdf">Unfiltered plots</a></p>',
    '<p class="note">Preview of the first 200 tested records (or skipped records if none tested). NA marks an unavailable estimate; see the audit. Log Bayes factors use natural logarithms. Slider -1 = recessive, 0 = additive, +1 = dominant, oriented to the globally minor allele.</p>',
    paste0('<table><thead><tr>',paste0('<th>',primary,'</th>',collapse=''),'</tr></thead><tbody>'),body,'</tbody></table>')
  ia_text(html,file.path(summary,"index.html"))
  source(file.path(root,"code/plot_leads.R"),local=TRUE)
  plot_initialization(root)
  cat("Saved complete six-column lead table, detailed lead table, audit and plots.\n")
}
if(sys.nframe()==0L) {
  a <- commandArgs(TRUE);if(length(a)!=1L)stop("Expected run directory")
  aggregate_initialization(normalizePath(a[1],winslash="/",mustWork=TRUE))
}
