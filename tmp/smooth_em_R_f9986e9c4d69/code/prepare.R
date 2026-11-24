make_initial_priors <- function(comparison, tissues) {
  grid <- seq(-1,1,length.out=17);columns <- sprintf("w_%02d",1:17)
  if(!isTRUE(all.equal(comparison$settings$p_cutoff, .01))) stop("Starting density must use p < 1e-2")
  dg <- comparison$diagnostics[comparison$diagnostics$model=="Smooth",,drop=FALSE]
  z <- comparison$weights[comparison$weights$model=="Smooth",,drop=FALSE]
  if(anyDuplicated(dg$tissue) || !setequal(dg$tissue,tissues) ||
     !all(dg$accepted %in% TRUE) || !setequal(z$tissue,tissues)) stop("Every cached tissue needs an accepted Smooth fit")
  W <- t(vapply(tissues,function(t) {
    x <- z[z$tissue==t,,drop=FALSE];x <- x[order(x$delta),,drop=FALSE]
    if(nrow(x)!=17L || max(abs(x$delta-grid))>1e-12 ||
       any(!is.finite(x$fitted_mass)) || any(x$fitted_mass<0) ||
       abs(sum(x$fitted_mass)-1)>1e-8) stop("Invalid smooth fitted mass for ",t)
    .8*x$fitted_mass/sum(x$fitted_mass)+.2/17
  },numeric(17)))
  colnames(W) <- columns
  stopifnot(max(abs(rowSums(W)-1))<1e-12,all(W>=1/85-1e-12))
  data.frame(tissue=tissues,W,check.names=FALSE,row.names=NULL)
}

prepare_run <- function(root) {
  source(file.path(root,"code/scan_core.R"),local=TRUE)
  source(file.path(root,"code/slide_prior_em_utils.R"),local=TRUE)
  source(file.path(root,"code/load_slider.R"),local=TRUE)
  load_slider(root,file.path(root,"code"))
  cache <- readLines(file.path(root,"CACHE_ROOT"),warn=FALSE)
  ready <- readRDS(file.path(cache,"inputs/READY.rds"))
  stopifnot(identical(ready$config_sha256,readLines(file.path(root,"CACHE_CONFIG_SHA256"),warn=FALSE)))
  expected <- list(min_maf=.05,hwe_threshold=1e-8,min_samples=50L,min_allele_count=5L,
    cis_window=5e5,scaled_beta_variance=.2,delta_grid=ia_grid(),delta_prior=rep(1/17,17))
  if(!identical(ready$settings,expected))stop("Cached preprocessing/QC changed")
  genes <- as.data.frame(data.table::fread(file.path(cache,"inputs/genes.csv"),
    colClasses=c(index="integer",gene="character",chromosome="character")))
  if(nrow(genes)!=ready$n_genes || anyDuplicated(genes$index) || anyDuplicated(genes$gene))stop("Invalid cached manifest")
  comparison <- readRDS(file.path(root,"inputs/source_comparison.rds"))
  priors <- make_initial_priors(comparison,ready$tissues)
  settings <- spe_settings();settings$max_iter <- 5000L
  model <- list(schema=1L,settings=settings,tissues=ready$tissues,genes=genes,
    data_table_version=ready$data_table_version,slider_version=as.character(getNamespaceVersion("susieRSlidePrior")),
    prior_source_settings=comparison$settings,p_cutoff=.01,floor_divisor=5,uniform_blend=.2)
  ia_csv(genes,file.path(root,"inputs/genes.csv"))
  ia_save(ready,file.path(root,"inputs/READY.rds"))
  ia_save(model,file.path(root,"model.rds"))
  ia_csv(priors,file.path(root,"initial_priors.csv"))
  ia_csv(data.frame(column=spe_columns(),delta=spe_grid()),file.path(root,"delta_grid.csv"))
  dg <- comparison$diagnostics[comparison$diagnostics$model=="Smooth",,drop=FALSE]
  dg <- dg[match(ready$tissues,dg$tissue),,drop=FALSE]
  dg$starting_minimum <- apply(as.matrix(priors[spe_columns()]),1,min)
  dg$starting_sum <- rowSums(priors[spe_columns()])
  ia_csv(dg,file.path(root,"initial_prior_audit.csv"))
  ia_text(capture.output(sessionInfo()),file.path(root,"inputs/setup_sessionInfo.txt"))
  cat("Prepared",nrow(genes),"genes,",length(ready$tissues),"tissues; L=10; initial mass >= 1/85.\n")
}
if(sys.nframe()==0L) {
  a <- commandArgs(TRUE);if(length(a)!=1L)stop("Expected run root")
  prepare_run(a[1])
}
