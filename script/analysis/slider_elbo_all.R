# Run from the susie_mix root in R. No packages, Slurm or refitting needed.
# All iteration-capped fits, including fits without credible sets.
elbo <- local({
  root <- "slider_fit_npmle_unimod/current"
  audit <- file.path(root, "fit_audit.csv")
  out <- "output/slider_elbo_all"
  cache <- file.path(out, paste0("paths-v1-", unname(tools::md5sum(audit))))
  dir.create(cache, recursive = TRUE, showWarnings = FALSE)

  a <- subset(read.csv(audit, stringsAsFactors = FALSE), status == "iteration_cap",
              select = c(method, index, gene, tissue, fit_max_iter, fit_tol,
                         niter, elbo, source_run_id))
  stopifnot(nrow(a) > 0, all(a$niter == a$fit_max_iter), all(is.finite(a$elbo)))
  rownames(a) <- NULL
  print(with(a, table(method, fit_max_iter)))
  write.csv(a, file.path(out, "final_elbo.csv"), row.names = FALSE)

  # Read each gene file once. Save complete ELBO histories in resumable batches.
  groups <- split(seq_len(nrow(a)), paste(a$method, a$index))
  batches <- split(groups, ceiling(seq_along(groups) / 250))
  read_gene <- function(ii) {
    i <- ii[1]
    path <- file.path(root, a$method[i], "iteration_001", "results",
                      sprintf("gene_%06d.rds", a$index[i]))
    z <- readRDS(path)
    stopifnot(isTRUE(z$complete), z$method == a$method[i], z$index == a$index[i],
              all(z$gene == a$gene[ii]), all(z$run_id == a$source_run_id[ii]))
    lapply(ii, function(j) {
      v <- z$tissues[[a$tissue[j]]]
      f <- v$fit_slide_prior
      e <- as.numeric(f$elbo)
      if (!isTRUE(v$status == "iteration_cap" && !f$converged &&
                  length(e) == a$niter[j] && all(is.finite(e)) &&
                  abs(tail(e, 1) - a$elbo[j]) < 1e-6))
        stop("Invalid saved fit in ", path, " for ", a$tissue[j])
      list(row = j, n_cs = length(f$sets$cs), elbo = e)
    })
  }

  n_cs <- integer(nrow(a))
  delta <- matrix(NA_real_, nrow(a), 10L)
  colnames(delta) <- c(paste0("delta_lag", 9:1), "last_elbo_delta")
  a$path_batch <- NA_integer_
  for (b in seq_along(batches)) {
    message("ELBO batch ", b, " / ", length(batches))
    file <- file.path(cache, sprintf("batch_%04d.rds", b))
    if (file.exists(file)) {
      paths <- readRDS(file)
    } else {
      paths <- do.call(c, unname(lapply(batches[[b]], read_gene)))
      tmp <- tempfile(tmpdir = cache)
      saveRDS(paths, tmp)
      stopifnot(file.rename(tmp, file))
    }
    ii <- vapply(paths, function(p) p$row, integer(1))
    stopifnot(identical(ii, unlist(batches[[b]], use.names = FALSE)))
    a$path_batch[ii] <- b
    n_cs[ii] <- vapply(paths, function(p) p$n_cs, integer(1))
    delta[ii, ] <- t(vapply(paths, function(p) diff(tail(p$elbo, 11L)), numeric(10)))
  }
  stopifnot(all(is.finite(delta)))
  a$n_cs <- n_cs
  a <- cbind(a, as.data.frame(delta))
  a$last_small <- abs(a$last_elbo_delta) < 1e-3
  a$all10_small <- rowSums(abs(delta) >= 1e-3) == 0
  write.csv(a, file.path(out, "elbo_increments.csv"), row.names = FALSE)
  message("Complete ELBO histories in ", cache, ". Each row refers to final_elbo.csv.")
  a
})



elbo <- read.csv(
  "output/slider_elbo_all/elbo_increments.csv"
)
print(aggregate(cbind(last_small, all10_small) ~ method + fit_max_iter + fit_tol,
                data = elbo, FUN = function(x) round(100 * mean(x), 2)))




dim(elbo[which(elbo$last_elbo_delta>1e-2),]
)
tt=elbo[which(elbo$last_elbo_delta>1e-3),]
table(tt$n_cs)
table(tt$method)

tt=elbo[which(elbo$last_elbo_delta>5*1e-3),]
table(tt$n_cs)
table(tt$method)


tt=elbo[which(elbo$last_elbo_delta>1e-2),]
table(tt$n_cs)
table(tt$method)



by(
  abs(elbo$last_elbo_delta),
  list(elbo$method, elbo$fit_max_iter),
  quantile,
  probs = c(0, .05,   .5, .9, .99, .999, .999, 1)
)




aggregate(
  cbind(last_small, all10_small) ~ method + fit_max_iter,
  data = subset(elbo, n_cs > 0),
  FUN = function(x) round(100 * mean(x), 3)
)
