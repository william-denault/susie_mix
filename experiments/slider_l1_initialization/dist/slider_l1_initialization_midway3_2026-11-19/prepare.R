# Validate and reference the existing expression cache; never rebuild it.
prepare_cache <- function(root) {
  source(file.path(root,"code/scan_core.R"),local=TRUE)
  cache <- readLines(file.path(root,"CACHE_ROOT"),warn=FALSE)
  fingerprint <- readLines(file.path(root,"CACHE_CONFIG_SHA256"),warn=FALSE)
  ready <- readRDS(file.path(cache,"inputs/READY.rds"))
  if(!identical(ready$config_sha256,fingerprint))stop("Wrong cached READY identity")
  expected <- list(min_maf=.05,hwe_threshold=1e-8,min_samples=50L,min_allele_count=5L,
    cis_window=5e5,scaled_beta_variance=.2,delta_grid=ia_grid(),delta_prior=rep(1/17,17))
  if(!identical(ready$settings,expected))stop("Cached model/QC differs from original scan")
  if(as.character(packageVersion("data.table"))!=ready$data_table_version)stop("R module data.table differs from cached setup")
  genes <- as.data.frame(data.table::fread(file.path(cache,"inputs/genes.csv"),
    colClasses=c(index="integer",gene="character",chromosome="character")))
  if(nrow(genes)!=ready$n_genes || anyDuplicated(genes$index) || anyDuplicated(genes$gene))stop("Invalid cached gene manifest")
  cov <- readRDS(file.path(cache,"inputs/covariates.rds"))
  if(anyDuplicated(cov$SAMPID) || any(!is.finite(cov$total_read_count)) ||
     !setequal(sort(unique(as.character(cov$SMTS))),ready$tissues))stop("Invalid cached expression/sample metadata")
  first <- which(genes$status=="ready")
  if(length(first)<3L)stop("Need three ready genes for smoke test")
  selected <- head(first,2L)
  # Include a chromosome-6 locus near the MHC when available, as a third region.
  extra <- setdiff(which(genes$status=="ready" & genes$chromosome=="6"),selected)
  if(length(extra))extra <- extra[order(abs(genes$tss[extra]-32000000))]
  if(!length(extra))extra <- setdiff(first,selected)
  selected <- c(selected,extra[1])
  for(i in selected) {
    input <- readRDS(file.path(cache,"inputs/genes",sprintf("gene_%06d.rds",genes$index[i])))
    if(input$metadata$index!=genes$index[i] || input$metadata$gene!=genes$gene[i] ||
       !identical(input$sample_ids,as.character(cov$SAMPID)) || length(input$count)!=nrow(cov))stop("Invalid selected gene cache")
  }
  ia_csv(genes,file.path(root,"inputs/genes.csv"))
  ia_csv(genes[selected,,drop=FALSE],file.path(root,"inputs/smoke_genes.csv"))
  ia_save(ready,file.path(root,"inputs/READY.rds"))
  ia_text(capture.output(sessionInfo()),file.path(root,"inputs/prepare_sessionInfo.txt"))
  cat("Reusing cached expression. Smoke genes:",paste(genes$gene[selected],collapse=", "),"\n")
}
if(sys.nframe()==0L) {
  a <- commandArgs(TRUE);if(length(a)!=1L)stop("Expected repair root")
  prepare_cache(a[1])
}
