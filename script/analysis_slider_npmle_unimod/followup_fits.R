# Source the frozen runtime's slider_em_utils.R and agreement_functions.R first.
# All matrices below are indexed by rows of signals, not by CS number.

ff_snp_id <- function(snps) {
  # GTEx v8 IDs sometimes include the PLINK counted allele after the build.
  # Preserve REF/ALT order, including for strand-ambiguous sites.
  pattern <- paste0("^(?:chr)?((?:[1-9]|1[0-9]|2[0-2]|X|Y|MT?)_[1-9][0-9]*_",
                    "([ACGT]+)_(?!\\2_)([ACGT]+)_b38)(?:_(?:\\2|\\3))?$")
  ok <- grepl(pattern, snps, perl = TRUE)
  if (!all(ok)) stop("Invalid GRCh38 variant ID: ", snps[which(!ok)[1L]])
  sub(pattern, "chr\\1", snps, perl = TRUE)
}

# Only the retained, comparable CSs enter the one-to-one matching. Keep the
# overlap degree as well so a split signal cannot masquerade as a disjoint CS.
ff_classify <- function(a, b, comparable = TRUE) {
  na <- nrow(a)
  nb <- nrow(b)
  z <- rbind(as.data.frame(a), as.data.frame(b))
  z$model <- rep(c("additive", "slider"), c(na, nb))
  z$n_additive <- rep.int(na, na + nb)
  z$n_slider <- rep.int(nb, na + nb)
  z$class <- rep.int("unpaired", na + nb)
  z$pair <- z$degree <- rep.int(NA_integer_, na + nb)
  z$jaccard <- rep.int(NA_real_, na + nb)
  z$changed_lead <- rep.int(NA, na + nb)
  z$additional <- z$clean_additional <- rep.int(FALSE, na + nb)
  if (!comparable || !nrow(z)) return(z)

  matched <- 0L
  if (!na || !nb) {
    z$class <- if (na) "lost" else "new"
    z$degree <- 0L
  } else {
    ov <- sem_cs_overlaps(a, b)
    z$degree <- as.integer(c(ov$additive_degree, ov$slider_degree))
    z$class <- ifelse(z$degree > 0L, "unmatched_overlap", "non_overlapping")
    m <- ov$matches
    matched <- nrow(m)
    if (matched) {
      idx <- c(m$add_index, na + m$slider_index)
      z$class[idx] <- "shared"
      z$pair[idx] <- rep(seq_len(matched), 2L)
      z$jaccard[idx] <- rep(m$jaccard, 2L)
      changed <- !m$same_lead
      if ("lead_tied" %in% names(z))
        changed[z$lead_tied[m$add_index] | z$lead_tied[na + m$slider_index]] <- NA
      z$changed_lead[idx] <- rep(changed, 2L)
    }
  }
  z$additional <- z$model == "slider" & is.na(z$pair) & nb > na
  z$clean_additional <- z$additional & matched == na
  z
}

# Native lbf_variable is conditional on the SNP. For the discrete Slider fit
# delta has already been averaged under its prior. Check posterior consistency
# without recovering, rescaling, or reweighting these BFs from alpha.
ff_bf_status <- function(fit, ell, model) {
  if (model == "slider" &&
      (!identical(fit[["delta_method"]], "fixed discrete prior") ||
       !identical(fit[["log_bf_type"]], "beta integrated analytically; delta averaged over fixed prior")))
    return("unverified_delta_integration")
  bf <- fit[["lbf_variable"]]
  if (!is.matrix(bf) || !is.numeric(bf) || !identical(dim(bf), dim(fit$alpha)))
    return("invalid_or_missing_lbf_variable")
  if (!is.null(colnames(bf)) && !identical(colnames(bf), colnames(fit$alpha)))
    return("lbf_snp_order_mismatch")
  if (!is.null(rownames(bf)) && !is.null(rownames(fit$alpha)) &&
      !identical(rownames(bf), rownames(fit$alpha))) return("lbf_component_order_mismatch")
  prior <- fit[["pi"]]
  if (!is.numeric(prior) || length(prior) != ncol(bf) || any(!is.finite(prior)) ||
      any(prior <= 0) || abs(sum(prior) - 1) > 1e-6 ||
      (!is.null(names(prior)) && !identical(names(prior), colnames(fit$alpha))))
    return("invalid_or_missing_snp_prior")
  x <- bf[ell, ]
  if (any(!is.finite(x))) return("nonfinite_lbf")
  joint <- x + log(prior)
  offset <- max(joint)
  total <- offset + log(sum(exp(joint - offset)))
  if (max(abs(exp(joint - total) - fit$alpha[ell, ])) > 1e-6) return("lbf_alpha_mismatch")
  saved <- fit[["lbf"]]
  if (!is.null(saved)) {
    # Some additive SuSiE versions add sqrt(machine epsilon) to each prior
    # weight before computing the scalar component log normalizer.
    valid <- total
    if (model == "additive")
      valid <- c(total, offset + log(sum(exp(x - offset) * (prior + sqrt(.Machine$double.eps)))))
    if (!is.numeric(saved) || !is.finite(saved[ell]) || !any(abs(valid - saved[ell]) < 1e-6))
      return("lbf_normalizer_mismatch")
  }
  "ok"
}

ff_missing <- function(status, detail = NA_character_) {
  list(status = status, detail = detail, n = NA_integer_, converged = NA,
       snps = character(), cs = data.frame(), n_cs = NA_integer_)
}

ff_extract <- function(x, model, min_purity) {
  if (is.null(x)) return(ff_missing("missing_tissue"))
  slider <- model == "slider"
  fit <- x[[if (slider) "fit_slide_prior" else "susie_add"]]
  status <- x[["status"]]
  if (is.null(fit)) {
    if (length(status) != 1L || is.na(status) || status %in% c("ok", "iteration_cap"))
      status <- "missing_fit"
    return(ff_missing(status))
  }
  if (length(status) && !status %in% c("ok", "iteration_cap")) stop("Unexpected fit status")
  map <- x[[if (slider) "predictor_map" else "add_predictor_map"]]
  ids <- sem_snps(fit, map)
  if (slider && length(x[["snps"]]) && !identical(ids, as.character(x[["snps"]])))
    stop("Slider SNP order differs from checkpoint")
  if (!nrow(fit$alpha) || any(abs(rowSums(fit$alpha) - 1) > 1e-6))
    stop("Invalid component probability sum")
  if (!"cs" %in% names(fit[["sets"]])) stop("Missing CS results")
  cs <- sem_cs(fit)
  if (anyDuplicated(cs$component)) stop("Repeated CS component")
  if (!is.null(min_purity) && nrow(cs)) {
    if (any(!is.finite(cs$purity))) stop("Missing purity for thresholded comparison")
    cs <- cs[cs$purity > min_purity, , drop = FALSE]
  }
  sample_ids <- as.character(x[["sample_ids"]])
  n <- if (length(x[["n_ind"]])) x[["n_ind"]] else x[["n"]]
  if (!length(n) || is.na(n)) n <- if (length(sample_ids)) length(sample_ids) else NA_integer_
  if ((!is.na(n) && (!is.finite(n) || n != floor(n) || n <= 0)) ||
      (length(sample_ids) && (anyNA(sample_ids) || any(!nzchar(sample_ids)) ||
       anyDuplicated(sample_ids) || length(sample_ids) != n))) stop("Invalid sample metadata")
  list(status = "ok", detail = NA_character_, model = model, fit = fit, n = as.integer(n),
       sample_ids = sample_ids, snps = ids, cs = cs, n_cs = nrow(cs),
       converged = if (length(fit$converged)) isTRUE(fit$converged) else NA)
}

ff_details <- function(f, ids = NULL) {
  if (f$status != "ok") return(f)
  if (is.null(ids)) ids <- ff_snp_id(f$snps)
  if (anyDuplicated(ids)) stop("Duplicate biological SNP after removing counted allele")
  f$snps <- ids
  z <- f$cs
  if (!nrow(z)) return(f)
  fit <- f$fit
  z$component <- as.integer(z$component)
  z$lead_snp <- ids[z$lead_index]
  z$lead_alpha <- fit$alpha[cbind(z$component, z$lead_index)]
  z$lead_tied <- vapply(seq_len(nrow(z)), function(k)
    sum(fit$alpha[z$component[k], ] == z$lead_alpha[k]) > 1L, logical(1))
  z$members <- vapply(fit$sets$cs[z$cs_number], function(j) paste(ids[j], collapse = ";"), "")
  z$converged <- f$converged
  z$lbf_status <- vapply(z$component, function(i) ff_bf_status(fit, i, f$model), "")
  f$cs <- z
  f
}

ff_region <- function(gene, tissue, method, additive, slider, locus, min_purity = NULL, include_pip = FALSE) {
  invalid <- function(e) ff_missing("invalid_fit", conditionMessage(e))
  a <- tryCatch(ff_extract(additive, "additive", min_purity), error = invalid)
  b <- tryCatch(ff_extract(slider, "slider", min_purity), error = invalid)
  # Zero-CS fits still contribute all of their tested SNPs to marginal PIP bins.
  if (nrow(a$cs) || nrow(b$cs) || (include_pip && a$status == "ok" && b$status == "ok")) {
    same_ids <- identical(a$snps, b$snps)
    a <- tryCatch(ff_details(a), error = invalid)
    b <- tryCatch(ff_details(b, if (same_ids && a$status == "ok") a$snps), error = invalid)
  }
  available <- a$status == "ok" && b$status == "ok"
  sample_check <- "unavailable"
  n_common <- NA_integer_
  status <- "fit_unavailable"
  if (available) {
    if (length(a$sample_ids) && length(b$sample_ids)) {
      sample_check <- if (identical(a$sample_ids, b$sample_ids)) "ids_match" else "mismatch"
    } else if (is.finite(a$n) && is.finite(b$n)) {
      sample_check <- if (a$n == b$n) "counts_match_ids_unavailable" else "mismatch"
    }
    n_common <- if (identical(a$snps, b$snps)) length(a$snps) else sum(a$snps %in% b$snps)
    status <- if (sample_check == "mismatch") "sample_mismatch" else
      if (sample_check == "unavailable") "sample_unavailable" else
      if (n_common != length(a$snps) || n_common != length(b$snps)) "snp_mismatch" else "comparable"
  }
  paired <- status == "comparable"
  z <- ff_classify(a$cs, b$cs, paired)
  if (nrow(z)) {
    z$n_additive <- a$n_cs
    z$n_slider <- b$n_cs
    z$members <- z$lead_index <- NULL
    rownames(z) <- NULL
  }
  snps <- if (paired && (include_pip || nrow(z))) a$snps else if (nrow(z)) union(a$snps, b$snps) else character()
  pip <- NULL
  if (paired && include_pip) {
    # Marginal PIPs remain defined for fitted zero-CS regions. Keep their
    # tested sites in the denominator. Never substitute a missing PIP by zero.
    pip <- tryCatch({
      p <- cbind(additive = sem_pip(a$fit), slider = sem_pip(b$fit)[match(snps, b$snps)])
      if (any(p > 1 | p < 0)) stop("PIP outside [0,1]")
      p
    }, error = function(e) NULL)
  }
  alpha <- matrix(0, nrow(z), length(snps))
  tested <- matrix(FALSE, nrow(z), length(snps))
  lbf <- matrix(NA_real_, nrow(z), length(snps))
  for (f in list(a, b)) if (nrow(f$cs)) {
    i <- which(z$model == f$model)
    j <- match(f$snps, snps)
    tested[i, j] <- TRUE
    alpha[i, j] <- f$fit$alpha[z$component[i], , drop = FALSE]
    ok <- i[z$lbf_status[i] == "ok"]
    if (length(ok)) lbf[ok, j] <- f$fit$lbf_variable[z$component[ok], , drop = FALSE]
  }
  audit <- data.frame(gene, tissue, method, locus, status, sample_check,
    additive_status = a$status, slider_status = b$status,
    additive_detail = a$detail, slider_detail = b$detail,
    additive_converged = a$converged, slider_converged = b$converged,
    n_samples_additive = a$n, n_samples_slider = b$n,
    n_snps_additive = if (a$status == "ok") length(a$snps) else NA_integer_,
    n_snps_slider = if (b$status == "ok") length(b$snps) else NA_integer_,
    n_common_snps = n_common, n_additive = a$n_cs, n_slider = b$n_cs,
    n_matched_cs = if (paired) sum(z$model == "slider" & z$class == "shared") else NA_integer_,
    n_lbf_unavailable = sum(z$lbf_status != "ok"), row.names = NULL)
  audit$pip_status <- if (!include_pip) "not_requested" else if (!paired) "not_comparable" else
    if (is.null(pip)) "missing_or_invalid_pip" else "ok"
  list(gene = gene, tissue = tissue, method = method, locus = locus, snps = snps, pip = pip,
       signals = z, alpha = alpha, tested = tested, lbf = lbf, audit = audit)
}
