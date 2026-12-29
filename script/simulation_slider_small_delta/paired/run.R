#!/usr/bin/env Rscript
# Run from the original susie_mix project, with the two previous RCC plans.
options(stringsAsFactors=FALSE,warn=1)
Sys.umask("0077")
script <- normalizePath(sub("^--file=","",grep("^--file=",commandArgs(FALSE),value=TRUE)[1]))
folder <- dirname(script)
args <- commandArgs(TRUE)
action <- args[1]
if (!action %in% c("test","preflight","pilot","full","worker","report"))
  stop("Use preflight, pilot, full, report or test. Only pilot and full submit Slurm jobs.")
for (f in c("design","genotypes","fit_models","metrics","summaries","uniform","paired",
            "purity","report","scheduler"))
  source(file.path(folder,paste0(f,".R")))
snp_first <- file.exists(file.path(folder,"mix_compare.R"))
prefix <- if (snp_first) "paired_snp_" else "paired_"
if (snp_first) {
  source(file.path(folder,"mix_snp.R"))
  source(file.path(folder,"mix_compare.R"))
  message("MIX SNP-first summary and coding-first sensitivity analysis enabled.")
}

save_atomic <- function(x,path) {
  tmp <- tempfile(tmpdir=dirname(path))
  on.exit(unlink(tmp))
  saveRDS(x,tmp)
  if (!file.rename(tmp,path)) stop("Could not write ",path)
}

paired_hashes <- function() {
  files <- list.files(folder,pattern="[.](R|csv|txt)$",full.names=TRUE)
  setNames(unname(tools::md5sum(files)),basename(files))
}

check_plan <- function(p) {
  stopifnot(identical(p$hashes,paired_hashes()),!any(p$loci$prior_tissue=="Kidney"),
            all(p$loci$prior_tissue %in% rownames(p$priors)))
  if (p$settings$mode=="test") return(invisible(TRUE))
  stopifnot(identical(p$r_version,as.character(getRversion())),
            identical(p$versions,sd_load_models(libraries=p$libraries)))
  f <- p$source$files
  fi <- file.info(f$path)
  if (!isTRUE(all(fi$size==f$bytes & as.numeric(fi$mtime)==f$mtime)))
    stop("Source GTEx/PLINK inputs have changed. Check paths before running.")
  data.table::setDTthreads(1L)
}

generate <- function(mode) {
  p <- paired_reference(folder)
  p$design <- paired_design(p$settings,mode!="full")
  p$settings$profile <- "paired"
  if (snp_first) p$settings$mix_snp_first <- TRUE
  p$settings$slider_prior <- "21_tissue_npmle_and_uniform"
  p$settings$magnitudes <- c(0,p$settings$magnitudes)
  p$settings$mode <- mode
  p$hashes <- paired_hashes()
  if (mode!="full") {
    p$loci <- p$loci[1:2,]
    p$settings$n_rep <- 2L
  }
  if (mode=="test") {
    sd_load_models(bundle=folder,setup=TRUE)
    p$loci$gene <- "synthetic"
  }
  check_plan(p)
  n <- nrow(p$loci)*nrow(p$design)
  message(nrow(p$loci)," replicates x ",nrow(p$design)," phenotypes = ",n,
          " datasets, ",4*n," fresh fits. Kidney excluded.")
  p
}

run_rep <- function(p,id,out) {
  s <- p$settings
  stopifnot(id %in% p$loci$rep_id, p$loci$rep_id[id]==id)
  loc <- p$loci[id,]
  dest <- file.path(out,sprintf("rep_%04d",id))
  dir.create(dest,showWarnings=FALSE)
  done <- file.path(dest,"complete.rds")
  if (file.exists(done)) return(invisible(NULL))
  if (s$mode=="test") {
    set.seed(101+id)
    X <- matrix(rbinom(s$n*28,2,.30),s$n,28)
    colnames(X) <- paste0("s",1:ncol(X))
    g <- list(X=X,eligible=seq_len(ncol(X)),qc=data.frame(n_snps=ncol(X)))
  } else g <- sd_load_genotypes(p$source,loc,s$n,s$min_obs)
  draw <- sd_draw(g,id,s)
  if (s$mode!="test") sd_validate_draw(p$reference,id,g,draw)
  message("Locus ",loc$gene,", NPMLE tissue ",loc$prior_tissue,", SNPs ",ncol(g$X))
  groups <- split(seq_len(nrow(p$design)),ceiling(seq_len(nrow(p$design))/5))
  cells <- list()
  for (b in seq_along(groups)) {
    cache <- file.path(dest,sprintf("block_%03d.rds",b))
    if (!file.exists(cache)) {
      rows <- lapply(groups[[b]],function(i) {
        d <- p$design[i,]
        message("Replicate ",id,", cell ",d$cell,", K ",d$k,", |delta| ",d$scenario,", PVE ",d$pve)
        t0 <- proc.time()[3]
        z <- paired_cell(g,draw,d,loc,p$priors,s)
        z$timing <- data.frame(rep_id=id,cell=d$cell,seconds=unname(proc.time()[3]-t0),
                               status=if(is.null(z$skipped)) "ok" else z$skipped)
        z
      })
      save_atomic(rows,cache)
    }
    cells <- c(cells,readRDS(cache))
  }
  combine <- function(key) sd_bind(Filter(Negate(is.null),lapply(cells,"[[",key)))
  record <- list(performance=combine("performance"),effects=combine("effects"),purity=combine("purity"),
                 timing=combine("timing"),qc=cbind(loc,g$qc))
  if (snp_first) for (key in c("dosage","coding","legacy_p","legacy_e"))
    record[[key]] <- combine(key)
  stopifnot(identical(record$timing$cell,p$design$cell))
  save_atomic(record,done)
  message("Finished replicate ",id)
}

sd_collect <- function(plan,out) {
  stopifnot(identical(plan$hashes,paired_hashes()), identical(isTRUE(plan$settings$mix_snp_first),snp_first))
  paths <- file.path(out,sprintf("rep_%04d/complete.rds",plan$loci$rep_id))
  if (any(!file.exists(paths))) stop("Missing replicate(s) ",paste(which(!file.exists(paths)),collapse=", "),
                                    ". Inspect worker logs, then resume with the same command.")
  records <- lapply(paths,readRDS)
  join <- function(key) sd_bind(lapply(records,"[[",key))
  p <- join("performance")
  e <- join("effects")
  audit <- join("purity")
  t <- join("timing")
  ids <- function(x) paste(x$rep_id,x$cell)
  stopifnot(!anyDuplicated(ids(t)),nrow(t)==nrow(plan$loci)*nrow(plan$design),
            nrow(p)==4*sum(t$status=="ok"),nrow(audit)==3*sum(t$status=="ok"),
            !any(p$prior_tissue=="Kidney"),all(p$prior_tissue==plan$loci$prior_tissue[p$rep_id]))
  for (m in c("additive","slider","uniform","mix"))
    stopifnot(identical(ids(p[p$method==m,]),ids(t[t$status=="ok",])))
  output <- file.path(out,"summary")
  dir.create(output,showWarnings=FALSE)
  write.csv(t,file.path(output,"timing.csv"),row.names=FALSE)
  write.csv(join("qc"),file.path(output,"loci_qc.csv"),row.names=FALSE)
  save_atomic(list(performance=p,effects=e,purity=audit),file.path(output,"replicates.rds"))
  if (snp_first) {
    old <- join("legacy_p")
    old_e <- join("legacy_e")
    stopifnot(identical(ids(old),ids(p[p$method=="mix",])))
    if (plan$settings$mode!="test")
      compare_archived(plan,rbind(p[p$method!="mix",],old),
                       rbind(e[e$method!="mix",],old_e),output)
    sd_mix_report(join("dosage"),join("coding"),p,old,output)
  } else if (plan$settings$mode!="test") compare_archived(plan,p,e,output)
  sd_purity_report(audit,output)
  sd_paired_report(p,e,output,folder,full=plan$settings$mode=="full")
  message(nrow(p)," completed fits. ",sum(t$status!="ok")," shared zero-variance omissions.")
  if (plan$settings$mode=="pilot")
    message("Projected CPU hours from two pilot loci: ",round(mean(t$seconds)*56000/3600,1))
  message("Results in ",normalizePath(output))
}

if (action %in% c("worker","report")) {
  out <- if(length(args)>1L) args[2] else file.path(Sys.getenv("SD_OUT","output/slider_small_delta"),paste0(prefix,"full"))
  plan <- readRDS(file.path(out,"plan.rds"))
  if (action=="worker") {
    check_plan(plan)
    run_rep(plan,as.integer(Sys.getenv("SLURM_ARRAY_TASK_ID")),out)
  } else sd_collect(plan,out)
} else {
  plan <- generate(if(action=="preflight") "full" else action)
  if (action=="preflight") {
    message("Preflight passed. No jobs submitted.")
    quit(status=0)
  }
  out <- if (action=="test") tempfile("synthetic_paired_") else
    file.path(Sys.getenv("SD_OUT","output/slider_small_delta"),paste0(prefix,action))
  dir.create(out,recursive=TRUE,showWarnings=FALSE)
  out <- normalizePath(out,mustWork=TRUE)
  file <- file.path(out,"plan.rds")
  if (file.exists(file)) {
    if (!identical(plan,readRDS(file))) stop("Existing plan differs. Use another SD_OUT for a new run.")
  } else {
    save_atomic(plan,file)
    write.csv(plan$loci,file.path(out,"loci.csv"),row.names=FALSE)
    write.csv(plan$design,file.path(out,"design.csv"),row.names=FALSE)
    write.csv(data.frame(delta=seq(-1,1,.125),uniform=1/17,t(plan$priors),check.names=FALSE),
              file.path(out,"priors.csv"),row.names=FALSE)
    capture.output(sessionInfo(),file=file.path(out,"sessionInfo.txt"))
  }
  message("Run directory ",out)
  if (action=="test") {
    for (id in 1:2) run_rep(plan,id,out)
    sd_collect(plan,out)
  } else sd_submit(plan,out)
}
