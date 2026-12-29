# Extract CS membership hits and saved per-CS purity from archived K=1 fits.
# Include an explicit row with missing purity when a method reports no CS.
source("script/simulatio_script_plot/simulation_design.R")
k1_old_methods <- c(additive="SuSiE",uniform="SuSiE-slide-prior",mix_old="SuSiE-mix")

k1_extract_fit <- function(x,method) {
  s <- x[[sim_set_fields[k1_old_methods[method]]]]
  cs <- if (method=="mix_old") x$cs_mix_as_additive_indices else s$cs
  n <- length(cs)
  stopifnot(length(s$cs)==n)
  if (!n) return(cbind(purity=NA_real_,hit=0L,size=0L))
  stopifnot(s$requested_coverage==.95,all(lengths(cs)>0))
  pu <- s$purity
  if (!is.null(names(cs)) && setequal(names(cs),rownames(pu))) {
    pu <- pu[names(cs),,drop=FALSE]
  } else if(n>1) stop("Ambiguous saved CS-to-purity alignment.")
  q <- pu[,"min.abs.corr"]
  stopifnot(length(q)==n,all(is.finite(q)),all(q>=0 & q<=1+1e-10))
  cbind(purity=q,hit=vapply(cs,function(j) x$true_pos %in% j,TRUE),
        size=vapply(cs,function(j) length(unique(j)),1L))
}

k1_old_chunk <- function(info) {
  archive <- new.env(parent=emptyenv())
  load(info$file,envir=archive)
  stopifnot(length(archive$results)==400L)
  expected <- unname(sim_effect_delta[which(as.numeric(info[sim_count_columns])==1L)])
  rows <- lapply(archive$results,function(x) {
    s <- x$settings
    stopifnot(length(x$true_pos)==1L, length(x$seed)==1, s$n==500L, s$L==10L,
              s$pve==info$pve, length(x$causal_delta)==1L,x$causal_delta==expected,
              all(s$slide_prior_grid==seq(-1,1,length.out=17)),
              all(s$slide_prior_weights==1/17))
    do.call(rbind,lapply(seq_along(k1_old_methods),function(m)
      cbind(seed=x$seed,arm=m,k1_extract_fit(x,names(k1_old_methods)[m]))))
  })
  z <- as.data.frame(do.call(rbind,rows))
  z$method <- names(k1_old_methods)[z$arm]
  z$arm <- NULL
  z$delta <- expected
  z$pve <- info$pve
  z
}

k1_extract_archive <- function(cache) {
  files <- list.files("simulation_results","[.]RData$",full.names=TRUE)
  a <- sim_parse_checkpoints(files)
  a <- a[rowSums(a[sim_count_columns])==1L & a$n==500 & a$fit_L==10,]
  stopifnot(nrow(a)==25L,all(table(a$pve)==5))
  hash <- tools::md5sum(c(a$file,"script/analysis/credible_sets/k1_purity_archive.R",
                          "script/simulatio_script_plot/simulation_design.R"))
  if (file.exists(cache)) {
    old <- readRDS(cache)
    stopifnot(identical(old$hash,hash))
    return(old$rows)
  }
  chunks <- vector("list",nrow(a))
  for(i in seq_len(nrow(a))) {
    message("Archived K=1 checkpoint ",i," / ",nrow(a))
    chunks[[i]] <- k1_old_chunk(a[i,])
  }
  z <- do.call(rbind,chunks)
  rownames(z) <- NULL
  keys <- unique(z[c("seed","method","delta","pve")])
  stopifnot(nrow(keys)==30000L, all(table(keys$delta,keys$pve,keys$method)==400L))
  dir.create(dirname(cache),showWarnings=FALSE,recursive=TRUE)
  saveRDS(list(hash=hash,rows=z),cache)
  z
}
