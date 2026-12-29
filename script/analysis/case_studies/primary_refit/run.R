#!/usr/bin/env Rscript
# Run from the susie_mix root. This job writes reduced summaries only.
bundle <- "primary_refit"
for (f in c("helpers.R","slider_em_utils.R","models.R","score.R","subsample.R"))
  source(file.path(bundle,f),local=TRUE)

read_plan <- function() {
  plan <- read.csv(file.path(bundle,"targets.csv"),stringsAsFactors=FALSE,na.strings="")
  stopifnot(nrow(plan)==8L,sum(plan$role=="main")==4L,!anyDuplicated(plan[c("gene","tissue")]),
            all(plan$primary!=plan$secondary))
  plan
}
label_case <- function(x,row,method) {
  if (!nrow(x)) return(data.frame())
  data.frame(gene=row$gene,tissue=row$tissue,role=row$role,prior=method,x,row.names=NULL)
}

process_gene <- function(g,zz,shared,rows) {
  methods <- c("npmle","unimodal")
  results <- list()
  all_tissues <- list()
  for (m in methods) {
    z <- zz[[m]]
    s <- z$settings
    stopifnot(s$min_n_rec==5,s$min_obs==5,s$L==10,!s$standardize,
              s$estimate_prior_method=="EM",s$min_abs_corr==.5,
              all(rows$tissue %in% names(z$tissues)))
    if (g$gene=="CYP4F11") {
      stopifnot(length(shared$m$tissues)==27L,setequal(names(z$tissues),shared$m$tissues))
      tags <- sub_tags
      for (k in names(tags)) stopifnot(all(rows[[k]]==tags[[k]]))
      for (t in shared$m$tissues) {
        v <- z$tissues[[t]]
        if (is.null(v$fit_slide_prior)) {
          u <- data.frame(tag=names(tags),snp=unname(tags),available=NA)
        } else {
          d <- make_design(g,t,s)
          f <- check_slider(v,d)
          u <- tag_summary(f,d$X,tags)
          u$n <- nrow(d$X)
          u$n_hp <- sum(sem_cs(f)$purity>.5)
          # Repeated observations in two tissues can come from the same donors.
          # Report only aggregate overlap with each of the two reference samples.
          for (ref in c("Thyroid","Adrenal Gland")) {
            shared_ids <- intersect(rownames(d$X),as.character(z$tissues[[ref]]$sample_ids))
            suffix <- if(ref=="Thyroid") "thyroid" else "adrenal"
            u[[paste0("shared_n_",suffix)]] <- length(shared_ids)
            u[[paste0("shared_n2_",suffix)]] <- vapply(u$snp,function(snp) {
              if(!snp %in% colnames(d$X)) return(NA_integer_)
              as.integer(sum(d$X[shared_ids,snp]==2))
            },integer(1))
          }
        }
        all_tissues[[length(all_tissues)+1L]] <- data.frame(
          gene=g$gene,tissue=t,prior=m,status=v$status,u,row.names=NULL)
      }
    }
  }
  for (i in seq_len(nrow(rows))) {
    r <- rows[i,,drop=FALSE]
    t <- r$tissue
    d <- make_design(g,t,zz$npmle$settings)
    message(g$gene," / ",t,"   n=",nrow(d$X),"  p=",ncol(d$X))
    base <- fit_additive(d)
    for (m in methods) {
      message("  ",m)
      z <- zz[[m]]
      v <- z$tissues[[t]]
      old <- check_slider(v,d)
      prior <- shared$impl$spe_prior(shared$m$priors[[m]],t)
      stopifnot(isTRUE(all.equal(as.numeric(old$delta_prior),prior,tolerance=1e-10)))
      a <- paired_fits(r,d,old,prior,z$settings,shared$impl,base)
      results[[length(results)+1L]] <- lapply(a,label_case,row=r,method=m)
    }
  }
  if (length(all_tissues)) results[[length(results)+1L]] <- list(cyp_all_tissues=sem_bind(all_tissues))
  results
}

combine <- function(results) {
  keys <- unique(unlist(lapply(results,names)))
  out <- lapply(keys,function(k) sem_bind(lapply(results,"[[",k)))
  names(out) <- keys
  h <- out$contrasts
  stopifnot(nrow(h)==16L,!anyDuplicated(h[c("gene","tissue","prior")]),
            nrow(out$cyp_all_tissues)==27*2*4,
            all(h$full[h$role=="main"]),all(out$targets$p_size>0))
  out
}

main <- function(args) {
  id <- Sys.getenv("SLURM_JOB_ID")
  mode <- if (length(args)) args[1] else "main"
  stopifnot(grepl("^[0-9]+$",id),mode %in% c("main","subsample"))
  if (mode=="main") stopifnot(length(args)<=1L)
  reps <- if(length(args)==2L) as.numeric(args[2]) else 20L
  stopifnot(length(args)<=2L,is.finite(reps),reps==as.integer(reps),reps>=1L)
  out <- file.path("summary","analysis",paste0("primary_refit_",mode,"_",id))
  if (!dir.create(out,showWarnings=FALSE,recursive=TRUE,mode="0700"))
    stop("Cannot create a fresh output directory: ",out)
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
  plan <- read_plan()
  if (mode=="subsample") plan <- subset(plan,gene=="CYP4F11" & tissue=="Thyroid")
  genes <- unique(plan$gene)
  methods <- if(mode=="main") c("npmle","unimodal") else "npmle"
  files <- setNames(c(manifest,file.path(m$cache,"inputs","covariates.rds"),
                      file.path(bundle,"SHA256SUMS"),code),c("manifest","covariates","release",scan))
  for (gene in genes) {
    idx <- m$genes$index[match(gene,m$genes$gene)]
    stopifnot(length(idx)==1L,!is.na(idx))
    leaf <- sprintf("gene_%06d.rds",idx)
    files[paste(gene,"input")] <- file.path(m$cache,"inputs","genes",leaf)
    files[paste(gene,methods)] <- file.path(cur,methods,"iteration_001","results",leaf)
  }
  hashes <- setNames(unname(tools::md5sum(files)),names(files))
  stopifnot(!anyNA(hashes))
  results <- list()
  for (gene in genes) {
    message("Reading frozen inputs for ",gene)
    idx <- m$genes$index[match(gene,m$genes$gene)]
    g <- cp_gene_inputs(shared,gene)
    zz <- setNames(lapply(methods,function(meth) {
      z <- readRDS(files[[paste(gene,meth)]])
      stopifnot(isTRUE(z$complete),z$index==idx,z$method==meth,z$gene==gene,
                z$input_md5==hashes[[paste(gene,"input")]])
      z
    }),methods)
    if (mode=="main") {
      results <- c(results,process_gene(g,zz,shared,plan[plan$gene==gene,,drop=FALSE]))
    } else {
      y <- make_design(g,"Thyroid",zz$npmle$settings)
      old <- check_slider(zz$npmle$tissues[["Thyroid"]],y)
      pr <- shared$impl$spe_prior(m$priors$npmle,"Thyroid")
      check_replay(old,run_mask(y,old,pr,zz$npmle$settings,shared$impl,seq_len(ncol(y$X))))
      tables <- sub_run(g,zz$npmle,shared,reps=reps,n=c(115L,141L))
    }
    rm(g,zz)
    gc(FALSE)
  }
  if (mode=="main") {
    tables <- combine(results)
    print(tables$contrasts[,c("gene","tissue","prior","additive_susie","all_fixed",
                                  "primary_only","primary_fixed","full","pip_s_full","pip_s_primary_fixed")])
  } else print(subset(tables$subsample_summary,tag=="primary"))
  stopifnot(identical(unname(hashes),unname(tools::md5sum(files))))
  tables$inputs <- data.frame(source=names(files),md5=unname(hashes))
  for(k in names(tables)) write.csv(tables[[k]],file.path(out,paste0(k,".csv")),row.names=FALSE,na="")
  writeLines(c(paste("RCC",id,mode),"Matched SuSiE refits follow September workhorse 664a9b1f7.",
      "Slider uses each saved gene's cold-start settings and tissue prior.",
      capture.output(sessionInfo())),file.path(out,"provenance.txt"))
  writeLines(paste(mode,id),file.path(out,"COMPLETE"))
}

if (sys.nframe()==0L) main(commandArgs(TRUE))
