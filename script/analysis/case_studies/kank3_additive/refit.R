#!/usr/bin/env Rscript
# A standalone audit of the missing KANK3 / Testis entry.
# The two Slider fits are read-only. Only the additive model is fitted.
bundle <- "kank3_additive"
for (f in c("fit_models.R","export.R","slider_em_utils.R","case_panels.R"))
  source(file.path(bundle, f), local=TRUE)

baseline_audit <- function(path) {
  if (!file.exists(path)) return("No historical gene file")
  z <- tryCatch(readRDS(path),error=identity)
  if (inherits(z,"error")) return(paste("Read error",conditionMessage(z)))
  if (!is.null(z[["error"]])) return(paste("Additive gene error",z[["error"]]))
  err <- attr(z,"tissue_errors",exact=TRUE)[["Testis"]]
  if (!is.null(err)) return(paste("Testis error",err))
  if (is.null(z[["Testis"]][["susie_add"]])) return("No saved Testis additive fit or recorded exception")
  "A Testis additive fit is now present. This analysis still creates a separate matched refit."
}

# Mirrors the tissue selection in runtime/scan/worker.R.
design <- function(g) {
  cov <- g$cov
  ph <- g$ia_pheno(cov[cov$SMTS=="Testis",,drop=FALSE],rownames(g$X),g$settings$min_samples)
  stopifnot(ph$status=="ok",!anyDuplicated(ph$ids),all(is.finite(ph$y)))
  X <- g$X[ph$ids,,drop=FALSE]
  sx <- colSums(X)
  keep <- sx >= g$settings$min_n_rec & colSums(X*X)-sx*sx/nrow(X)>0
  X <- X[,keep,drop=FALSE]
  stopifnot(nrow(X)==length(ph$y),all(X %in% 0:2),ncol(X)>0L,!anyDuplicated(colnames(X)))
  list(X=X,y=as.numeric(ph$y),mean_read=ph$mean_read,median_read=ph$median_read)
}

check_slider <- function(v, d) {
  X <- d$X
  f <- v$fit_slide_prior
  stopifnot(v$status %in% c("ok","iteration_cap"),
            identical(as.character(v$sample_ids),rownames(X)), v$n==nrow(X),
            v$n_snps==ncol(X),identical(as.character(v$snps),colnames(X)),
            identical(sem_validate_slider(f),colnames(X)),
            same(v$mean_read,d$mean_read),same(v$median_read,d$median_read))
  counts <- cbind(colSums(X==0),colSums(X==1),colSums(X==2))
  stopifnot(all(counts==f$genotype_counts[,as.character(0:2),drop=FALSE]))
  # Check an independent association summary from the stored sample.
  r <- as.numeric(cor(X,d$y))
  stat <- abs(r)*sqrt((nrow(X)-2)/pmax(0,1-r*r))
  p <- min(2*pt(stat,df=nrow(X)-2,lower.tail=FALSE))
  stopifnot(isTRUE(all.equal(p,v$min_pv,tolerance=1e-7,scale=max(p,1e-300))))
  f
}

# September workhorse at 664a9b1f7. Generate the permutation before the
# first fit to reproduce the RNG state for CS purity subsampling.
fit_additive <- function(d) {
  stopifnot(as.character(packageVersion("susieR"))=="0.14.2")
  set.seed(1L)
  invisible(sample(d$y))
  f <- susieR::susie(d$X,d$y,L=10,standardize=FALSE,estimate_prior_method="EM",
                     min_abs_corr=0,coverage=.95,max_iter=100,tol=.001,
                     n_purity=100,verbose=FALSE)
  f$call <- NULL
  stopifnot(identical(sem_snps(f),colnames(d$X)),all(is.finite(f$elbo)))
  f
}

ell <- function(f) {
  stopifnot(length(f$elbo)>0,length(f$KL)>0,all(is.finite(f$KL)))
  val <- as.numeric(tail(f$elbo,1L)+sum(f$KL))
  stopifnot(is.finite(val))
  val
}

model_summary <- function(f, model, X) {
  ids <- sem_snps(f)
  slider <- model!="additive"
  tab <- sem_cs(f)
  pip <- sem_pip(f)
  if (slider) {
    leads <- sem_cs_rows(f,NULL,"KANK3","Testis",list(high_purity=.5))
    stopifnot(nrow(leads)>0L,identical(tab$cs,leads$cs))
  }
  comp <- sem_bind(lapply(seq_len(nrow(tab)),function(k) {
    j <- tab$lead_index[k]
    e <- tab$component[k]
    ii <- f$sets$cs[[k]]
    bf <- component_bf(f,e,j,model)
    stopifnot(bf$lbf_status=="ok",is.finite(tab$purity[k]))
    meta <- if (slider) leads[k, c("lead_delta_mean","lead_lfsr","cs_delta_mean",
                                    "cs_lfsr","lead_delta_forced","cs_forced_mass")]
    row <- data.frame(gene="KANK3", tissue="Testis", model=model, cs=tab$cs[k],
      component=e, n_snps=length(ii), purity=tab$purity[k], high_purity=tab$purity[k]>.5,
      lead_snp=ids[j],lead_pip=pip[j],lead_alpha=f$alpha[e,j],bf,
      lead_position=sem_coordinates(ids[j])$position,
      lead_n0=sum(X[,j]==0),lead_n1=sum(X[,j]==1),lead_n2=sum(X[,j]==2),
      lead_tied=sum(abs(f$alpha[e,ii]-f$alpha[e,j])<1e-12)>1L,
      members=paste(ids[ii],collapse=";"),row.names=NULL)
    if (slider) cbind(row,meta) else row
  }))
  profile <- cp_profile(f,ids,tab,slider)
  pips <- data.frame(gene="KANK3",tissue="Testis",model=model,snp=ids,
    position=sem_coordinates(ids)$position,pip=pip,
    cs=if (nrow(tab)) profile$cs[profile$member] else NA_character_,
    delta_sign_lfsr_05=profile$sig,is_lead=seq_along(ids) %in% tab$lead_index)
  list(components=comp,pips=pips,ell=ell(f),n=nrow(tab))
}

compare <- function(fits, X) {
  stopifnot(identical(names(fits),c("additive","npmle","unimodal")))
  z <- lapply(names(fits),function(model) model_summary(fits[[model]],model,X))
  names(z) <- names(fits)
  comp <- sem_bind(lapply(z,"[[","components"))
  comp$overlap_hp <- comp$overlap_low <- comp$nearest_additive_cs <- NA_character_
  comp$nearest_additive_lead_bp <- NA_real_
  a <- which(comp$model=="additive")
  for (i in which(comp$model!="additive")) {
    ids <- strsplit(comp$members[i],";",fixed=TRUE)[[1L]]
    intersecting <- a[vapply(strsplit(comp$members[a],";",fixed=TRUE),
                             function(s) length(intersect(ids,s))>0L,logical(1))]
    comp$overlap_hp[i] <- paste(comp$cs[intersecting[comp$high_purity[intersecting]]],collapse=";")
    comp$overlap_low[i] <- paste(comp$cs[intersecting[!comp$high_purity[intersecting]]],collapse=";")
    if (length(a)) {
      dist <- abs(comp$lead_position[a]-comp$lead_position[i])
      comp$nearest_additive_lead_bp[i] <- min(dist)
      comp$nearest_additive_cs[i] <- paste(comp$cs[a[dist==min(dist)]],collapse=";")
    }
  }
  regions <- do.call(rbind,lapply(names(z)[-1L],function(model) {
    data.frame(gene="KANK3",tissue="Testis",method=model,sample_check="ids_match",
      n_additive=nrow(X),n_slider=nrow(X),n_common_snps=ncol(X),
      additive_ell=z$additive$ell,slider_ell=z[[model]]$ell,
      likelihood_difference=2*(z[[model]]$ell-z$additive$ell),status="matched_refit",
      n_cs_additive=z$additive$n,n_cs_slider=z[[model]]$n,
      n_snps_additive=ncol(X),n_snps_slider=ncol(X))
  }))
  list(regions=regions,sets=comp[,seq_len(match("lbf_status",names(comp)))],
       components=comp,pips=sem_bind(lapply(z,"[[","pips")))
}

validate_export <- function(tables, expected) {
  k <- function(x) paste(x$gene,x$tissue,x$model,x$cs)
  z <- subset(tables$sets,model!="additive")
  stopifnot(!anyDuplicated(k(z)),!anyDuplicated(k(expected)),setequal(k(z),k(expected)))
  e <- expected[match(k(z),k(expected)),]
  stopifnot(all(z$lead_snp==e$lead_snp),all(z$n_snps==e$n_snps))
  for (v in c("component_lbf","lead_lbf","purity","lead_pip","lead_alpha"))
    stopifnot(all(abs(z[[v]]-e[[v]]) < 1e-7))
}

main <- function() {
  id <- Sys.getenv("SLURM_JOB_ID")
  stopifnot(grepl("^[0-9]+$",id))
  out <- file.path("summary","analysis",paste0("kank3_additive_",id))
  if (!dir.create(out,showWarnings=FALSE,recursive=TRUE,mode="0700"))
    stop("Output already exists or is not writable: ",out)
  base <- "results/KANK3.rds"
  old <- baseline_audit(base)
  writeLines(old,file.path(out,"original_status.txt"))
  message("Historical record: ",old)
  sd_load_models(bundle=bundle,setup=TRUE,need_data_table=TRUE)
  home <- "slider_fit_npmle_unimod"
  cur <- file.path(home,"current")
  manifest <- file.path(cur,"manifest.rds")
  m <- readRDS(manifest)
  for (f in c("scan/scan_core.R","scan/fit_helpers.R")) {
    stopifnot(identical(unname(tools::md5sum(file.path(home,"runtime",f))),m$code[[f]]))
  }
  idx <- m$genes$index[match("KANK3",m$genes$gene)]
  stopifnot(idx==7565L,m$settings$min_n_rec==5,m$settings$L==10,
            !m$settings$standardize,m$settings$estimate_prior_method=="EM")
  filename <- sprintf("gene_%06d.rds",idx)
  input <- file.path(m$cache,"inputs","genes",filename)
  shared <- cp_load_inputs(home)
  g <- cp_gene_inputs(shared,"KANK3")
  d <- design(g)
  stopifnot(identical(dim(d$X),c(211L,2491L)))
  methods <- c("npmle","unimodal")
  paths <- file.path(cur,methods,"iteration_001","results",filename)
  sources <- c(manifest,paths,input,file.path(m$cache,"inputs","covariates.rds"),
               file.path(bundle,"SHA256SUMS"))
  hashes <- unname(tools::md5sum(sources))
  stopifnot(!anyNA(hashes))
  sliders <- setNames(lapply(seq_along(methods),function(i) {
    s <- readRDS(paths[i])
    stopifnot(isTRUE(s$complete),s$index==idx,s$method==methods[i],s$gene=="KANK3",
              s$input_md5==hashes[4L])
    check_slider(s$tissues[["Testis"]],d)
  }),methods)
  message("Both saved Slider fits match the same 211 donors and 2491 SNPs. Fitting additive SuSiE.")
  a <- fit_additive(d)
  result <- compare(c(list(additive=a),sliders),d$X)
  validate_export(result,read.csv(file.path(bundle,"expected.csv")))
  stopifnot(identical(hashes,unname(tools::md5sum(sources))))
  for (name in names(result))
    write.csv(result[[name]],file.path(out,paste0(name,".csv")),row.names=FALSE,na="")
  write.csv(data.frame(input=c("manifest","npmle","unimodal","expression","covariates","bundle"),
                       md5=hashes),file.path(out,"inputs.csv"),row.names=FALSE)
  writeLines(c(paste("Job",id),"Matched additive refit for KANK3 Testis only",
               "September 664a9b1f7, L=10 EM, standardize=FALSE, min_abs_corr=0, max_iter=100, tol=.001",
               paste("Saved Slider fits verified against job 66173564."),capture.output(sessionInfo())),
             file.path(out,"provenance.txt"))
  # Private fit stays on RCC. The review archive only includes reduced statistics.
  saveRDS(a,file.path(out,"additive_fit.rds"))
  print(result$regions)
  print(result$sets[,c("model","cs","n_snps","purity","lead_snp","lead_pip","component_lbf","lead_lbf")])
  writeLines(paste("Matched additive refit",id),file.path(out,"COMPLETE"))
}

if (sys.nframe()==0L) main()
