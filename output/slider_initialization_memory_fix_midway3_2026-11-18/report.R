make_report <- function(root,report_root,scope) {
  if(!scope%in%c("smoke","full"))stop("Invalid scope")
  cache <- readLines(file.path(root,"CACHE_ROOT"),warn=FALSE)
  source(file.path(root,"code/aggregate.R"),local=TRUE)
  aggregate_initialization(root,report_root,cache)
  d <- as.data.frame(readRDS(file.path(report_root,"summary/lead_snps_details.rds")))
  ok <- d$status=="ok"
  genes <- as.data.frame(data.table::fread(file.path(report_root,"inputs/genes.csv")))
  checks <- data.frame(index=genes$index,gene=genes$gene,
    valid_lead_rows=vapply(genes$gene,function(g)sum(d$gene==g & ok),integer(1)))
  write.csv(checks,file.path(report_root,"gene_validation.csv"),row.names=FALSE)
  if(!any(ok))stop("FAILED_NO_ESTIMATES: zero usable association rows; no success marker")
  required <- c("p_additive","lBF_slider","posterior_mean_slider","n","n_snps_tested")
  if(any(!is.finite(as.matrix(d[ok,required]))) || any(d$n[ok]<50) ||
     any(d$n_snps_tested[ok]<1) || any(d$p_additive[ok]<0|d$p_additive[ok]>1))stop("Invalid association estimates")
  if(scope=="smoke" && (nrow(checks)!=3L || any(checks$valid_lead_rows<2L) || any(d$gene_job_outcome!="completed")))
    stop("SMOKE_FAILED: all three genes must complete and each must have real association estimates")
  source(file.path(root,"code/export_likelihoods.R"),local=TRUE)
  n <- export_slider_likelihoods(report_root,file.path(report_root,"likelihoods"),file.path(root,"code/likelihood_helpers.R"))
  if(!is.finite(n)||n<=0L)stop("FAILED_NO_ESTIMATES: empty likelihood export")
  write.table(data.frame(scope=scope,genes=nrow(genes),valid_lead_rows=sum(ok),likelihood_rows=n,
    unavailable_rows=sum(!ok),failed_genes=sum(checks$gene%in%unique(d$gene[d$gene_job_outcome=="failed"]))),
    file.path(report_root,"validation.tsv"),sep="\t",row.names=FALSE,quote=FALSE)
  cat("Validated",scope,":",sum(ok),"association and",n,"likelihood rows.\n")
}
if(sys.nframe()==0L) {
  a <- commandArgs(TRUE);if(length(a)!=3L)stop("Expected run root, report root and scope")
  make_report(a[1],a[2],a[3])
}
