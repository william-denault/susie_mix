# Plot-only extraction. Keep original summary/case checkpoints unchanged.
# Equivalent to susie_get_pip(fit, prune_by_cs = TRUE, prior_tol = 1e-9),
# including prior-variance filtering and optional component slot weights.
sem_cs_pruned_pip <- function(fit, prior_tol = 1e-9) {
  a <- fit$alpha
  if (!is.matrix(a) || !ncol(a) || any(!is.finite(a)) || any(a < 0 | a > 1))
    stop("Invalid alpha matrix for CS-pruned PIPs.")
  if (!is.null(fit$null_index) && fit$null_index > 0L)
    stop("Explicit null SNP is not supported in these GTEx case plots.")
  cs <- sem_cs(fit)
  keep <- if (nrow(cs)) unique(cs$component) else integer()
  if (is.numeric(fit$V)) {
    if (length(fit$V) != nrow(a) || any(!is.finite(fit$V))) stop("Invalid component prior variances.")
    keep <- intersect(keep, which(fit$V > prior_tol))
  }
  if (!length(keep)) return(rep(0, ncol(a)))
  a <- a[keep, , drop = FALSE]
  if (!is.null(fit$slot_weights)) {
    w <- fit$slot_weights
    if (length(w) != nrow(fit$alpha) || any(!is.finite(w)) || any(w < 0 | w > 1))
      stop("Invalid component slot weights.")
    a <- sweep(a, 1, w[keep], `*`)
  }
  # Retain the selected components' probabilities at ALL SNPs, including
  # their posterior tails outside the CS member lists. No baseline subtraction.
  as.numeric(1 - apply(1 - a, 2, prod))
}

sem_case_plot_fit <- function(x, model) {
  field <- if (model == "slider") "fit_slide_prior" else "susie_add"
  map_field <- if (model == "slider") "predictor_map" else "add_predictor_map"
  if (is.null(x) || is.null(x[[field]])) return(list(status = "missing_fit"))
  fit <- x[[field]]; ids <- sem_snps(fit, x[[map_field]])
  cs <- sem_cs(fit); selected <- sem_selected_cs(fit)
  list(status = "ok", snps = ids, pip_raw = sem_pip(fit), pip_cs_pruned = sem_cs_pruned_pip(fit),
    cs = if (nrow(cs)) cs$cs[selected] else rep(NA_character_, length(ids)),
    component = if (nrow(cs)) cs$component[selected] else rep(NA_integer_, length(ids)),
    n_cs = nrow(cs), likelihood_metric = sem_likelihood_metric(fit), sample_ids = x$sample_ids,
    n = if (length(x$n_ind)) x$n_ind else if (length(x$n)) x$n else NA_integer_)
}

sem_get_case_plot_models <- function(s, gene) {
  signature <- sem_model_comparison_signature(s, gene)
  path <- file.path(s$output_dir, "plot_data", "cs_pruned_pips", paste0(gene, ".rds"))
  saved <- if (file.exists(path)) tryCatch(readRDS(path), error = function(e) NULL) else NULL
  if (!is.null(saved) && identical(saved$plot_schema, 1L) && identical(saved$signature, signature)) return(saved)
  message("Extracting CS-pruned plotting PIPs: ", gene)
  # Read each large gene file once, extracting the likelihood annotation in
  # the same pass. Do not change the cache used by the running agreement job.
  slider <- sem_read_gene(sem_gene_path(s, gene), s)
  additive <- readRDS(file.path(s$baseline_dir, paste0(gene, ".rds")))
  tissues <- sort(unique(c(names(slider), names(additive))))
  extract <- function(x, model) tryCatch(sem_case_plot_fit(x, model), error = function(e)
    list(status = "invalid_fit", message = conditionMessage(e)))
  entries <- setNames(lapply(tissues, function(tissue) {
    a <- extract(additive[[tissue]], "additive"); b <- extract(slider[[tissue]], "slider")
    sample_check <- "unavailable"
    if (a$status == "ok" && b$status == "ok") {
      if (length(a$sample_ids) && length(b$sample_ids)) {
        sample_check <- if (identical(as.character(a$sample_ids), as.character(b$sample_ids))) "ids_match" else "mismatch"
      } else if (is.finite(a$n) && is.finite(b$n)) {
        sample_check <- if (a$n == b$n) "counts_match_ids_unavailable" else "mismatch"
      }
      if (is.finite(a$n) && is.finite(b$n) && a$n != b$n) sample_check <- "mismatch"
    }
    difference <- if (a$status == "ok" && b$status == "ok" &&
        sample_check %in% c("ids_match", "counts_match_ids_unavailable") &&
        is.finite(a$likelihood_metric) && is.finite(b$likelihood_metric))
      2 * (b$likelihood_metric - a$likelihood_metric) else NA_real_
    a$sample_ids <- b$sample_ids <- NULL
    list(additive = a, slider = b, sample_check = sample_check, likelihood_difference = difference)
  }), tissues)
  if (!identical(signature, sem_model_comparison_signature(s, gene))) stop("Input changed during PIP extraction: ", gene)
  result <- list(plot_schema = 1L, signature = signature, gene = gene, tissues = entries,
    method = "CS-pruned PIPs; active components in sets$cs_index; prior_tol=1e-9; slot weights when available")
  sem_save(result, path)
  result
}

sem_case_pruned_pips <- function(cache, models, tissue) {
  if (inherits(models, "error")) stop(conditionMessage(models))
  expected <- list(input = models$signature$slider, baseline = models$signature$additive)
  if (!identical(cache$input_signature, expected))
    stop("Case provenance differs from the original fits or is unavailable; refresh 03 for this case.")
  e <- models$tissues[[tissue]]
  if (is.null(e)) stop("Tissue missing from original fits: ", tissue)
  if (e$sample_check == "mismatch") stop("Original additive/slider sample mismatch.")
  tab <- cache$pip
  tab$pip_cs_pruned <- NA_real_
  for (model in c("SuSiE 1.0", "SuSiE slider")) {
    key <- if (model == "SuSiE slider") "slider" else "additive"
    f <- e[[key]]
    if (f$status != "ok") stop(model, " unavailable for CS pruning: ", f$status, " ", f$message)
    i <- which(tab$model == model); j <- match(tab$snp[i], f$snps)
    if (length(i) != length(f$snps) || anyNA(j) || anyDuplicated(j)) stop(model, " SNPs differ from cached case.")
    if (!isTRUE(all.equal(as.numeric(tab$pip[i]), as.numeric(f$pip_raw[j]), tolerance = 1e-12)) ||
        !identical(as.character(tab$cs[i]), as.character(f$cs[j])) ||
        !identical(as.integer(tab$component[i]), as.integer(f$component[j])) ||
        !identical(as.integer(cache$case[[paste0("n_cs_", key)]]), as.integer(f$n_cs)))
      stop(model, " PIPs/CS assignments differ from cached case; refresh 03 for this case.")
    tab$pip_cs_pruned[i] <- f$pip_cs_pruned[j]
  }
  tab
}
