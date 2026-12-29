# Recover per-phenotype sufficient statistics without saving genotypes or fits.
source("script/simulatio_script_plot/simulation_design.R")
bk_cuts <- c(50,60,70,80,90,95,99)
bk_methods <- c(additive="SuSiE",uniform="SuSiE-slide-prior",mix_old="SuSiE-mix")
bk_file <- "script/analysis/credible_sets/by_k_archive.R"
bk_audit <- "plot/sim_plot/summary_cache/file_audit.csv"
bk_files <- function() {
  f <- list.files("simulation_results","[.]RData$",full.names=TRUE)
  a <- sim_parse_checkpoints(f)
  b <- read.csv(bk_audit)
  j <- match(basename(f),b$file)
  stopifnot(length(f)==600L, !anyNA(j),!anyDuplicated(j),all(a$n==500 & a$fit_L==10),
            all(rowSums(a[sim_count_columns])==b$K[j]),all(a$pve==b$pve[j]))
  a <- cbind(a,b[j,c("K","scenario","configuration","included","saved","errors")])
  # Process the single-type configurations first.
  a[order(rowSums(a[sim_count_columns]>0),a$K,a$file),]
}

bk_extract_fit <- function(x,m) {
  s <- x[[sim_set_fields[bk_methods[m]]]]
  cs <- if(m=="mix_old") x$cs_mix_as_additive_indices else s$cs
  if(!length(cs)) {
    stopifnot(!length(s$cs))
    return(integer(3L*length(bk_cuts)))
  }
  stopifnot(length(cs)==length(s$cs),s$requested_coverage==.95,all(lengths(cs)>0))
  pu <- s$purity
  if (!is.null(names(cs)) && setequal(names(cs),rownames(pu))) {
    pu <- pu[names(cs),,drop=FALSE]
  } else if(length(cs)>1) stop("Ambiguous CS names.")
  q <- pu[,"min.abs.corr"]
  stopifnot(length(q)==length(cs),all(is.finite(q)&q>.5&q<=1+1e-10))
  # A CS may cover several causal SNPs, and a causal SNP can hit several sets.
  hit <- matrix(unlist(lapply(cs,function(j) x$true_pos %in% j),use.names=FALSE),
                nrow=length(x$true_pos))
  h <- colSums(hit)>0L
  best <- apply(hit*q[col(hit)],1L,max)
  as.integer(c(colSums(outer(q,bk_cuts/100,">")),
               colSums(outer(q[h],bk_cuts/100,">")),
               colSums(outer(best,bk_cuts/100,">"))))
}

bk_checkpoint <- function(i,files,out,version) {
  a <- files[i,]
  path <- file.path(out,sprintf("cell_%03d.rds",i))
  key <- list(md5=unname(tools::md5sum(a$file)),input=a$file,version=version)
  if(file.exists(path)) {
    stopifnot(identical(readRDS(path)$key,key))
    return(TRUE)
  }
  e <- new.env(parent=emptyenv())
  load(a$file,envir=e)
  err <- vapply(e$results,function(x) !is.null(x$error),TRUE)
  fits <- e$results[!err]
  stopifnot(length(err)==a$saved,sum(err)==a$errors,length(fits)==a$included)
  expected <- sort(rep(unname(sim_effect_delta),as.numeric(a[sim_count_columns])))
  seeds <- vapply(fits,function(x) {
    s <- x$settings
    stopifnot(length(unique(x$true_pos))==a$K,length(x$true_pos)==a$K,
        s$n==500,s$L==10,s$pve==a$pve,length(x$causal_delta)==a$K,
        all(sort(x$causal_delta)==expected),length(s$slide_prior_grid)==17,
        all(s$slide_prior_grid==sim_delta_grid),all(s$slide_prior_weights==1/17))
    x$seed
  },0)
  stopifnot(!anyDuplicated(seeds))
  scores <- lapply(names(bk_methods),function(m) {
    tab <- t(vapply(fits,bk_extract_fit,integer(3L*length(bk_cuts)),m=m))
    colnames(tab) <- paste0(rep(c("n","h","r"),each=length(bk_cuts)),bk_cuts)
    tab
  })
  names(scores) <- names(bk_methods)
  tmp <- tempfile(tmpdir=out)
  saveRDS(list(key=key,seed=seeds,scores=scores),tmp)
  stopifnot(file.rename(tmp,path))
  TRUE
}

bk_extract <- function(out,workers=1L) {
  dir.create(out,recursive=TRUE,showWarnings=FALSE)
  files <- bk_files()
  v <- tools::md5sum(c(bk_file,bk_audit,"script/simulatio_script_plot/simulation_design.R"))
  stopifnot(workers>=1,workers<=16)
  # File shards allow a restart after interruption. Each is tied to source hashes.
  if (workers>1) {
    cl <- parallel::makeCluster(workers)
    on.exit(parallel::stopCluster(cl))
    parallel::clusterCall(cl,function(wd,file) {
      setwd(wd)
      source(file)
      NULL
    },getwd(),bk_file)
  }
  for (b in split(seq_len(nrow(files)),ceiling(seq_len(nrow(files))/max(12,workers*4)))) {
    if(workers==1) lapply(b,bk_checkpoint,files=files,out=out,version=v) else
      parallel::parLapplyLB(cl,b,bk_checkpoint,files=files,out=out,version=v,chunk.size=1L)
    message("Archived ",max(b)," / ",nrow(files))
  }
  invisible(files)
}
if(sys.nframe()==0L) {
  args <- commandArgs(TRUE)
  stopifnot(length(args)==2L,grepl("^[a-zA-Z0-9_-]+$",args[1]))
  bk_extract(file.path("summary/simulation",args[1],"archive"),as.integer(args[2]))
}
