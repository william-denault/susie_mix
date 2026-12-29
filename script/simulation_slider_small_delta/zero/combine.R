# Called by the RCC collector after fitting only the matched additive control.
# The original uniform run and its summaries stay read-only.
combine_zero <- function(previous_summary, zero_summary, folder, engine_dir = "delta_uniform") {
  for (f in c("metrics.R","summaries.R")) source(file.path(engine_dir,f),local=TRUE)
  for (f in c("15_small_delta.R","16_small_delta_by_pve.R"))
    source(file.path(folder,f),local=TRUE)
  previous <- readRDS(file.path(previous_summary,"replicates.rds"))
  zero <- readRDS(file.path(zero_summary,"replicates.rds"))
  stopifnot(all(zero$effects$delta==0), all(zero$performance$scenario=="0.00"))
  # Rare exact cancellation at zero can remove a phenotype. Keep only complete
  # matches across all eight magnitudes for both the curves and the contrasts.
  join <- function(key) {
    a <- zero[[key]]
    b <- previous[[key]]
    ids <- c("rep_id","k","pve","method", if (key=="effects") "causal")
    id <- function(d) do.call(paste,d[ids])
    target <- id(a)
    stopifnot(!anyDuplicated(target))
    cells <- split(b[b$scenario!="mixed",], b$scenario[b$scenario!="mixed"])
    stopifnot(setequal(as.numeric(names(cells)),c(.05,.10,.20,.35,.50,.75,1)))
    matched <- lapply(cells,function(d) {
      i <- match(target,id(d))
      stopifnot(!anyNA(i), !anyDuplicated(id(d)))
      x <- d[i,]
      stopifnot(all(x$block==a$block),all(x$prior_tissue=="uniform"))
      if (key=="effects")
        stopifnot(all(x$beta_sign==a$beta_sign),max(abs(x$maf-a$maf))<1e-12)
      x
    })
    sd_bind(c(list(a),matched))
  }
  dat <- list(performance=join("performance"),effects=join("effects"))
  dest <- file.path(zero_summary,"matched")
  dir.create(dest,recursive=TRUE,showWarnings=FALSE)
  saveRDS(dat,file.path(dest,"replicates.rds"))

  # Does departing from additivity change the method's advantage over SuSiE?
  # Pair methods and magnitudes before calculating the replicate-block interval.
  p <- dat$performance
  part <- function(m) p[p$method==m,]
  a <- part("additive")
  rows <- lapply(c("slider","mix"),function(m) {
    b <- part(m)
    stopifnot(all(a$rep_id==b$rep_id),all(a$cell==b$cell),all(a$n_truth==b$n_truth))
    gain <- b$recovered-a$recovered
    base <- which(a$scenario=="0.00")
    id <- paste(a$rep_id,a$k,a$pve)
    i0 <- base[match(id,id[base])]
    stopifnot(!anyNA(i0),!anyDuplicated(id[base]))
    ids <- split(seq_len(nrow(a)),interaction(a$pve,a$scenario,drop=TRUE))
    sd_bind(lapply(ids,function(i) {
      r <- function(num) sd_ratio(num[i],a$n_truth[i],a$block[i])
      g <- r(gain)
      z <- r(gain[i0])
      change <- 100*sd_interval(g,z)
      data.frame(method=m, pve=a$pve[i[1]], abs_delta=as.numeric(a$scenario[i[1]]),
                 n_true=g$b, zero_gain_pp=100*z$value, gain_pp=100*g$value,
                 change_pp=change[1], lo95_pp=change[3], hi95_pp=change[4],row.names=NULL)
    }))
  })
  write.csv(sd_bind(rows),file.path(dest,"paired_change_from_zero.csv"),row.names=FALSE)
  figures <- file.path(dest,"figures")
  small_delta_by_pve(dest,figures,engine_dir)
  small_delta_by_pve(dest,figures,engine_dir,causal_count=1)
  message("Matched results and figures in ",dest)
  invisible(dest)
}
