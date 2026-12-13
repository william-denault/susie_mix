# Compact, read-only extraction from the original two saved model fits. Shared
# by the likelihood annotation in 05 and the agreement summary in 07.
sem_likelihood_metric <- function(fit) {
  elbo <- fit$elbo
  if (!is.numeric(elbo) || !length(elbo) || !is.finite(tail(elbo, 1))) return(NA_real_)
  kl <- fit$KL
  if (!is.numeric(kl) || !length(kl) || any(!is.finite(kl))) return(NA_real_)
  as.numeric(tail(elbo, 1) + sum(kl))
}
sem_compact_fit <- function(x, model) {
  field <- if (model == "slider") "fit_slide_prior" else "susie_add"
  map_field <- if (model == "slider") "predictor_map" else "add_predictor_map"
  if (is.null(x)) return(list(status = "missing_tissue", n_cs = NA_integer_))
  if (is.null(x[[field]])) return(list(status = if (length(x$status)) as.character(x$status)[1] else "missing_fit", n_cs = NA_integer_))
  fit <- x[[field]]; ids <- sem_snps(fit, x[[map_field]]); cs <- sem_cs(fit); pip <- sem_pip(fit)
  if (nrow(cs)) {
    cs$lead_snp <- ids[cs$lead_index]; cs$lead_pip <- pip[cs$lead_index]
    cs$members <- vapply(fit$sets$cs, function(j) paste(ids[j], collapse = ";"), character(1))
    cs$coverage <- vapply(seq_len(nrow(cs)), function(k) sum(fit$alpha[cs$component[k], fit$sets$cs[[k]]]), numeric(1))
  }
  list(status = "ok", fit_status = if (length(x$status)) x$status else if (isTRUE(fit$converged)) "converged" else "not_converged",
    n_cs = nrow(cs), cs = cs, snps = ids, pip = pip, n_snps = length(ids),
    n = if (length(x$n_ind)) x$n_ind else if (length(x$n)) x$n else NA_integer_, sample_ids = x$sample_ids,
    converged = isTRUE(fit$converged), likelihood_metric = sem_likelihood_metric(fit))
}
sem_model_comparison_signature <- function(s, gene) {
  list(schema = 1L, iteration = s$iteration,
    slider = sem_stamp(sem_gene_path(s, gene)),
    additive = sem_stamp(file.path(s$baseline_dir, paste0(gene, ".rds"))))
}
sem_model_comparison_path <- function(s, gene) file.path(s$output_dir, "model_comparison", "genes", paste0(gene, ".rds"))
sem_model_comparison_cached <- function(s, gene) {
  path <- sem_model_comparison_path(s, gene)
  z <- if (file.exists(path)) tryCatch(readRDS(path), error = function(e) NULL) else NULL
  if (is.null(z) || !identical(z$signature, sem_model_comparison_signature(s, gene))) return(NULL)
  z
}
sem_get_model_comparison <- function(s, gene, refresh = FALSE) {
  if (!refresh) {
    z <- sem_model_comparison_cached(s, gene)
    if (!is.null(z)) return(z)
  }
  signature <- sem_model_comparison_signature(s, gene)
  slider <- tryCatch(sem_read_gene(sem_gene_path(s, gene), s), error = identity)
  additive <- tryCatch(readRDS(file.path(s$baseline_dir, paste0(gene, ".rds"))), error = identity)
  tissues <- sort(unique(c(if (!inherits(slider, "error")) names(slider),
                           if (!inherits(additive, "error")) names(additive))))
  extract <- function(input, tissue, model) {
    if (inherits(input, "error")) return(list(status = "read_error", message = conditionMessage(input), n_cs = NA_integer_))
    tryCatch(sem_compact_fit(input[[tissue]], model), error = function(e)
      list(status = "invalid_fit", message = conditionMessage(e), n_cs = NA_integer_))
  }
  entries <- setNames(lapply(tissues, function(tissue) {
    a <- extract(additive, tissue, "additive"); b <- extract(slider, tissue, "slider")
    sample_check <- "unavailable"
    if (a$status == "ok" && b$status == "ok") {
      if (length(a$sample_ids) && length(b$sample_ids)) {
        sample_check <- if (identical(as.character(a$sample_ids), as.character(b$sample_ids))) "ids_match" else "mismatch"
      } else if (length(a$n) && length(b$n) && is.finite(a$n) && is.finite(b$n)) {
        sample_check <- if (a$n == b$n) "counts_match_ids_unavailable" else "mismatch"
      }
      if (sample_check != "mismatch" && is.finite(a$n) && is.finite(b$n) && a$n != b$n) sample_check <- "mismatch"
    }
    difference <- if (a$status == "ok" && b$status == "ok" && sample_check %in% c("ids_match", "counts_match_ids_unavailable") &&
        is.finite(a$likelihood_metric) && is.finite(b$likelihood_metric))
      2 * (b$likelihood_metric - a$likelihood_metric) else NA_real_
    common <- intersect(a$snps, b$snps)
    pa <- a$pip[match(common, a$snps)]; pb <- b$pip[match(common, b$snps)]
    pip_correlation <- if (length(common) >= 3L && sd(pa) > 0 && sd(pb) > 0) cor(pa, pb) else NA_real_
    # Retain CS membership, not whole-locus SNP vectors or sample IDs.
    a$sample_ids <- b$sample_ids <- NULL
    a$snps <- b$snps <- a$pip <- b$pip <- NULL
    list(additive = a, slider = b, sample_check = sample_check, likelihood_difference = difference,
         n_common_snps = length(common), pip_correlation = pip_correlation)
  }), tissues)
  errors <- c(if (inherits(slider, "error")) paste("slider:", conditionMessage(slider)),
              if (inherits(additive, "error")) paste("additive:", conditionMessage(additive)))
  z <- list(signature = signature, gene = gene, tissues = entries, errors = errors)
  if (!identical(signature, sem_model_comparison_signature(s, gene))) stop("Input changed during model extraction: ", gene)
  sem_save(z, sem_model_comparison_path(s, gene))
  z
}

sem_case_model_metric <- function(cache, model_comparison, tissue) {
  out <- list(value = NA_real_, status = "original fits unavailable", sample_check = NA_character_)
  if (inherits(model_comparison, "error")) { out$status <- conditionMessage(model_comparison); return(out) }
  e <- model_comparison$tissues[[tissue]]
  if (is.null(e)) return(out)
  out$sample_check <- e$sample_check
  # Never annotate cached PIPs with a metric from a different fit revision.
  expected <- list(input = model_comparison$signature$slider, baseline = model_comparison$signature$additive)
  if (!identical(cache$input_signature, expected)) {
    out$status <- "case provenance differs or is unavailable; refresh 03"; return(out)
  }
  if (e$additive$status != "ok" || e$slider$status != "ok") return(out)
  if (e$sample_check %in% c("mismatch", "unavailable")) { out$status <- paste("sample check:", e$sample_check); return(out) }
  out$value <- e$likelihood_difference
  out$status <- if (is.finite(out$value)) "ok" else "ELBO or KL missing/non-finite"
  out
}
