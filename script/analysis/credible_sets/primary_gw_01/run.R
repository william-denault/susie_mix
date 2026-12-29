# Run from the original susie_mix root. All raw inputs stay on Midway.
bundle <- "primary_gw_01"
for(k in c("helpers.R","slider_em_utils.R","models.R","signals.R","experiment.R"))
  source(file.path(bundle,k),local=TRUE)
home <- "slider_fit_npmle_unimod"
cur <- file.path(home,"current")
readtab <- function(name) read.csv(name,stringsAsFactors=FALSE,na.strings="",check.names=FALSE)
ref <- readtab(file.path(bundle,"frozen.csv"))
bench <- readtab(file.path(bundle,"benchmark.csv"))
fingerprint <- function(paths) {
  x <- setNames(unname(tools::md5sum(paths)),names(paths))
  stopifnot(!anyNA(x))
  x
}
scan <- function() {
  paths <- c(manifest=file.path(cur,"manifest.rds"))
  scripts <- c("scan/scan_core.R","scan/fit_helpers.R","scan/slide_prior_em_utils.R")
  paths[scripts] <- file.path(home,"runtime",scripts)
  stopifnot(all(fingerprint(paths)==ref$md5[match(names(paths),ref$source)]))
  shared <- cp_load_inputs(home)
  sys.source(paths[scripts[3]],envir=shared$impl)
  stopifnot(all(shared$m$code[scripts]==fingerprint(paths[scripts])),
    shared$m$proof$covariates==ref$md5[ref$source=="covariates"],
    file.exists(file.path(shared$m$ready$datadir,"plink2")))
  shared
}
file_paths <- function(shared,gene) {
  m <- shared$m;idx <- m$genes$index[match(gene,m$genes$gene)]
  stopifnot(length(idx)==1,!is.na(idx))
  leaf <- sprintf("gene_%06d.rds",idx)
  c(input=file.path(m$cache,"inputs","genes",leaf),
    additive=file.path("results",paste0(gene,".rds")),
    npmle=file.path(cur,"npmle","iteration_001","results",leaf),
    unimodal=file.path(cur,"unimodal","iteration_001","results",leaf))
}
load_gene <- function(shared,gene) {
  paths <- file_paths(shared,gene);h <- fingerprint(paths)
  if(gene %in% c("TSKS","CYP4F11")) {
    which <- c("input","npmle","unimodal")
    stopifnot(all(h[which]==ref$md5[match(paste(gene,which),ref$source)]))
  }
  idx <- shared$m$genes$index[match(gene,shared$m$genes$gene)]
  files <- lapply(paths[-1],readRDS)
  for(m in c("npmle","unimodal")) {
    x <- files[[m]]
    stopifnot(isTRUE(x$complete),x$index==idx,x$method==m,x$gene==gene,x$input_md5==h["input"])
  }
  # PLINK is only needed if a refit is possible. Cache a gene across its tissues.
  raw <- NULL
  get_design <- function(t,s) {
    if(is.null(raw)) raw <<- cp_gene_inputs(shared,gene)
    make_design(raw,t,s)
  }
  list(data=files,design=get_design,paths=paths,hash=h)
}
# Test fixed targets at the original positions separately from the analysis
# anchor. This matters when the top additive SNP is a proxy, as in thyroid.
benchmark <- function(d,inputs,impl,g,t) {
  ref <- bench[bench$gene==g & bench$tissue==t,,drop=FALSE]
  if(!nrow(ref)) return(data.frame())
  pos <- if(g=="TSKS") c("chr19_49762292_T_G_b38_T","chr19_49761973_C_T_b38_C")
         else c("chr19_15934939_G_A_b38_G","chr19_15917047_A_T_b38_A")
  ids <- colnames(d$X);p <- match(pos[1],ids);s <- match(pos[2],ids)
  stopifnot(!anyNA(c(p,s)))
  sem_bind(lapply(names(inputs),function(m) {
    x <- inputs[[m]]
    e <- engine(d,x$old,x$prior,x$settings,impl,p)
    z <- arms(e,p,seq_along(ids))
    sem_bind(lapply(names(z),function(nm) {
      obj <- z[[nm]]
      r <- ref[ref$prior==m & ref$model==nm,,drop=FALSE]
      err <- max(abs(c(obj$pip[p],obj$pip[s])-c(r$primary_pip,r$secondary_pip)))
      stopifnot(nrow(r)==1L,obj$converged,length(obj$native)==r$n_cs,err<1e-6)
      if(!is.na(r$s_cs_size)) stopifnot(any(hits(obj$native,s) & lengths(obj$native)==r$s_cs_size))
      data.frame(prior=m,arm=nm,P=pos[1],S=pos[2],n_cs=length(obj$native),
                 s_pip=obj$pip[s],pip_error=err,replay_error=e$replay)
    }))
  }))
}
with_id <- function(x,r) if(nrow(x)) data.frame(id=r$id,gene=r$gene,tissue=r$tissue,x,row.names=NULL) else data.frame()
split_snps <- function(x) if(is.na(x)) character() else strsplit(x,";",fixed=TRUE)[[1]]
run_region <- function(r,z,shared) {
  g <- r$gene;t <- r$tissue
  add <- z$data$additive[[t]];a <- add$susie_add
  v <- z$data$npmle$tissues[[t]];old <- v$fit_slide_prior
  ids <- sem_validate_slider(old)
  aid <- sem_snps(a,add$add_predictor_map)
  nadd <- if(length(add$n_ind)) add$n_ind else add$n
  if(!length(nadd)) nadd <- length(add$sample_ids)
  stopifnot(!anyDuplicated(v$sample_ids),nadd==r$n,v$n==r$n,length(ids)==r$p,
    setequal(ids,aid),identical(as.character(v$snps),ids),
    isTRUE(a$converged)==r$a_converged,isTRUE(old$converged)==r$s_converged)
  if(length(add$sample_ids)) stopifnot(identical(as.character(add$sample_ids),as.character(v$sample_ids)))
  aa <- sem_cs(a);sa <- sem_cs(old)
  ai <- which(aa$purity>.5);si <- which(sa$purity>.5)
  P <- split_snps(r$a_leads);anchors <- match(P,ids);p <- anchors[1]
  stopifnot(length(ai)==r$a_n,length(si)==r$s_n,nrow(aa)==r$a_raw,nrow(sa)==r$s_raw,
     identical(sort(aid[aa$lead_index[ai]]),sort(P)),
     identical(sort(ids[sa$lead_index[si]]),sort(split_snps(r$s_leads))),
     !anyNA(anchors),ids[p]==r$primary,
     abs(sem_pip(a)[match(r$primary,aid)]-r$a_pip)<1e-7)
  A <- lapply(a$sets$cs[ai],function(x) match(aid[x],ids))
  oi <- ai[match(r$primary,aid[aa$lead_index[ai]])]
  al <- a$alpha[aa$component[oi],a$sets$cs[[oi]]]
  eligible <- !old$delta_forced[p]
  info <- data.frame(P=ids[p],p_eligible=eligible,p_geno0=old$genotype_counts[p,"0"],
        p_geno1=old$genotype_counts[p,"1"],p_geno2=old$genotype_counts[p,"2"],
        anchor_tie=r$a_tie || sum(abs(al-max(al))<=1e-12)>1,
        additive_ids=length(add$sample_ids)>0,as.list(z$hash),row.names=NULL)
  res <- list(events=data.frame(),traces=data.frame())
  b <- data.frame()
  if(!eligible) {
    res$region <- data.frame(status="primary_forced",uncertain=FALSE)
  } else if(isTRUE(old$converged) && length(si)<2L && r$mode!="pilot") {
    # Increasing a stopping cap cannot change an already stopped full fit.
    res$region <- data.frame(status="stopped_below_two",ext_n=length(si),full_ok=TRUE,uncertain=FALSE)
  } else {
    d <- z$design(t,z$data$npmle$settings)
    inputs <- lapply(z$data[c("npmle","unimodal")],function(u) {
      m <- u$method
      if(m!="npmle") stopifnot(identical(d,z$design(t,u$settings)))
      f <- check_slider(u$tissues[[t]],d)
      if(m=="unimodal") stopifnot(length(native_sets(f))==r$u_n,all(f$delta_forced==old$delta_forced))
      list(old=f,prior=shared$impl$spe_prior(shared$m$priors[[m]],t),settings=u$settings)
    })
    if(r$mode=="pilot") b <- benchmark(d,inputs,shared$impl,g,t)
    all_add <- lapply(a$sets$cs,function(x) match(aid[x],ids))
    res <- test_region(d,inputs,shared$impl,p,anchors,A,native_sets(old),
                       pilot=r$mode=="pilot",add_reported=all_add)
  }
  region <- cbind(info,res$region)
  tables <- list(regions=region,events=res$events,traces=res$traces,benchmarks=b)
  lapply(tables,with_id,r=r)
}
atomic <- function(path,writer) {
  tmp <- tempfile(".part_",tmpdir=dirname(path))
  writer(tmp)
  stopifnot(file.rename(tmp,path))
}
worker <- function(plan,out,task,shared) {
  dir <- file.path(out,"parts",task)
  dir.create(dir,showWarnings=FALSE,recursive=TRUE,mode="0700")
  ck <- file.path(dir,"progress.rds")
  done <- if(file.exists(ck)) readRDS(ck) else list()
  q <- plan[plan$task==task,,drop=FALSE]
  stopifnot(nrow(q)>0,all(names(done) %in% as.character(q$id)))
  for(g in unique(q$gene)) {
    work <- q[q$gene==g & !q$id %in% names(done),,drop=FALSE]
    if(!nrow(work)) next
    message("Reading ",g)
    z <- load_gene(shared,g)
    for(i in seq_len(nrow(work))) {
      r <- work[i,];message("Starting ",g," / ",r$tissue," (",r$id,")")
      start <- proc.time()[3]
      obj <- run_region(r,z,shared)
      obj$regions$seconds <- unname(proc.time()[3]-start)
      obj$regions$job <- Sys.getenv("SLURM_JOB_ID")
      stopifnot(identical(z$hash,fingerprint(z$paths)))
      done[[as.character(r$id)]] <- obj
      atomic(ck,function(path) saveRDS(done,path,compress=FALSE))
      message("Completed ",length(done),"/",nrow(q)," ",obj$regions$status)
    }
    rm(z);gc(FALSE)
  }
  stopifnot(setequal(names(done),as.character(q$id)))
  paths <- character()
  for(nm in c("regions","events","traces","benchmarks")) {
    tab <- sem_bind(lapply(done,"[[",nm))
    if(!nrow(tab)) tab <- data.frame(id=integer())
    path <- file.path(dir,paste0(nm,".csv"))
    atomic(path,function(tmp) write.csv(tab,tmp,row.names=FALSE,na=""))
    paths[nm] <- path
  }
  hashes <- fingerprint(paths)
  atomic(file.path(out,"done",paste0(task,".ok")),function(tmp)
      writeLines(paste(hashes,names(paths)),tmp))
}
main <- function(args) {
  options(warn=1,stringsAsFactors=FALSE)
  action <- args[1];out <- args[2]
  stopifnot(action %in% c("setup","worker"),dir.exists(out))
  libs <- file.path(out,"libraries.rds")
  if(action=="setup") {
    sd_load_models(bundle=bundle,setup=TRUE,need_data_table=TRUE)
    if(file.exists(libs)) stopifnot(identical(readRDS(libs),.libPaths())) else saveRDS(.libPaths(),libs)
  } else sd_load_models(libraries=readRDS(libs),need_data_table=TRUE)
  plan <- readtab(file.path(out,"plan.csv"))
  shared <- scan()
  if(action=="setup") {
    stopifnot(!anyDuplicated(plan$id),all(plan$gene %in% shared$m$genes$gene),
       all(plan$primary==plan$a_lead),all(plan$a_n>0))
    writeLines(c(paste("Frozen manifest",ref$md5[ref$source=="manifest"]),
      paste("Job",Sys.getenv("SLURM_JOB_ID")),capture.output(sessionInfo())),
      file.path(out,"provenance.txt"))
    message("Preflight passed for ",nrow(plan)," gene-tissue pairs.")
  } else worker(plan,out,as.integer(args[3]),shared)
}
if(sys.nframe()==0L) main(commandArgs(TRUE))
