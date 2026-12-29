#!/usr/bin/env Rscript
bundle <- "cyp27_v1"
for (f in c("helpers.R","slider_em_utils.R","models.R","score.R","contrast.R"))
  source(file.path(bundle,f),local=TRUE)
methods_cyp <- c("npmle","unimodal")

publish <- function(results,dir,files,hashes) {
  tables <- combine(results)
  stopifnot(identical(unname(hashes),unname(tools::md5sum(files))),
            nrow(tables$filters)==4*nrow(tables$fits),nrow(tables$tags)==4*nrow(tables$fits),
            !anyDuplicated(tables$fits[c("tissue","prior","model")]),
            !anyDuplicated(tables$contrasts[c("tissue","prior")]))
  tables$inputs <- data.frame(source=names(files),md5=unname(hashes))
  if (!dir.create(dir,mode="0700")) stop("Output in use: ",dir)
  for(k in names(tables)) write.csv(tables[[k]],file.path(dir,paste0(k,".csv")),row.names=FALSE,na="")
  writeLines(c(paste("CYP4F11",basename(dirname(dir)),basename(dir)),
    "Each paired intervention is a cold Slider refit under the same tissue prior.",
    "Only the rs12985091 prior changes in primary_fixed. No predictors removed.",
    capture.output(sessionInfo())),file.path(dir,"provenance.txt"))
  print(tables$contrasts[,c("tissue","prior","result","full_s","fixed_s","full_sets","fixed_sets")],
        row.names=FALSE)
  rc <- system2(Sys.getenv("CYP27_PYTHON","python3"),c(file.path(bundle,"pack.py"),shQuote(dir)))
  if(rc!=0L) stop("Archive generation failed")
}

analyze <- function(g,shared,zz,t) {
  ans <- list()
  for(meth in methods_cyp) {
    z <- zz[[meth]]
    s <- z$settings
    v <- z$tissues[[t]]
    stopifnot(s$min_n_rec==5,s$min_obs==5,s$L==10,!s$standardize,
              s$estimate_prior_method=="EM",s$min_abs_corr==.5)
    d <- make_design(g,t,s)
    old <- check_slider(v,d)
    if(meth=="npmle") first <- d else stopifnot(identical(first,d))
    prior <- shared$impl$spe_prior(shared$m$priors[[meth]],t)
    stopifnot(isTRUE(all.equal(as.numeric(old$delta_prior),prior,tolerance=1e-10)))
    message("Fitting ",t," / ",meth," (",nrow(d$X)," donors)")
    w <- run_tissue(t,meth,d,old,prior,s,shared$impl)
    for(ref in focus) {
      donors <- intersect(rownames(d$X),z$tissues[[ref]]$sample_ids)
      suf <- if(ref=="Thyroid") "thyroid" else "adrenal"
      w$reference[[paste0("shared_n_",suf)]] <- length(donors)
      for(k in names(tags)) {
        id <- tags[[k]]
        w$reference[[paste0("shared_",k,"_n2_",suf)]] <-
          if(id %in% colnames(d$X)) sum(d$X[donors,id]==2) else NA_integer_
      }
    }
    ans[[meth]] <- w
  }
  combine(ans)
}

main <- function() {
  id <- Sys.getenv("SLURM_JOB_ID")
  stopifnot(grepl("^[0-9]+$",id))
  out <- file.path("summary","analysis",paste0("cyp27_v1_",id))
  if(!dir.create(out,showWarnings=FALSE,recursive=TRUE,mode="0700")) stop("Output in use: ",out)
  sd_load_models(bundle=bundle,setup=TRUE,need_data_table=TRUE)
  home <- "slider_fit_npmle_unimod"
  cur <- file.path(home,"current")
  manifest <- file.path(cur,"manifest.rds")
  m <- readRDS(manifest)
  scan <- c("scan/scan_core.R","scan/fit_helpers.R","scan/slide_prior_em_utils.R")
  code <- file.path(home,"runtime",scan)
  stopifnot(all(scan %in% names(m$code)),all(unname(tools::md5sum(code))==unname(m$code[scan])))
  shared <- cp_load_inputs(home)
  sys.source(code[3],envir=shared$impl)
  gene <- "CYP4F11"
  idx <- m$genes$index[match(gene,m$genes$gene)]
  stopifnot(length(idx)==1L,!is.na(idx))
  leaf <- sprintf("gene_%06d.rds",idx)
  files <- setNames(c(manifest,file.path(m$cache,"inputs","covariates.rds"),
      file.path(bundle,"SHA256SUMS"),code,file.path(m$cache,"inputs","genes",leaf),
      file.path(cur,methods_cyp,"iteration_001","results",leaf)),
      c("manifest","covariates","release",scan,"input",methods_cyp))
  hashes <- setNames(unname(tools::md5sum(files)),names(files))
  stopifnot(!anyNA(hashes),length(m$tissues)==27L,all(controls %in% m$tissues))
  g <- cp_gene_inputs(shared,gene)
  zz <- setNames(lapply(methods_cyp,function(meth) {
    z <- readRDS(files[[meth]])
    stopifnot(isTRUE(z$complete),z$index==idx,z$method==meth,z$gene==gene,
              z$input_md5==hashes[["input"]],setequal(names(z$tissues),m$tissues))
    z
  }),methods_cyp)
  results <- list()
  for(t in unique(c(controls,m$tissues))) {
    results[[t]] <- analyze(g,shared,zz,t)
    if(length(results)==2L) publish(results,file.path(out,"focus"),files,hashes)
    gc(FALSE)
  }
  publish(results,file.path(out,"all"),files,hashes)
  writeLines(id,file.path(out,"COMPLETE"))
}
if(sys.nframe()==0L) main()
