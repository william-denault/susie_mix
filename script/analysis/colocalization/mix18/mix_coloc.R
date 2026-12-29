# SNP-level SuSiE-MIX evidence for single-component colocalization.
# Source mix_snp.R, slider_em_utils.R, agreement_functions.R,
# followup_fits.R and followup_coloc.R first. No refitting is required.

# For a predictor (j,c), w[j,c] is the probability assigned to its column
# in the fit. A tissue's coding mass is divided among its RETAINED columns.
# The BF conditional on biological SNP j averages B[j,c] with weights
# w[j,c]/sum_c w[j,c]. Leave the SNP prior out of this BF. The coloc
# engine subsequently uses its own uniform per-SNP priors on common SNPs.
mc18_bfs <- function(x, map, alpha, components) {
  fit <- x$weighted_fit_mix
  m <- x$mix_predictor_map
  n <- ncol(alpha)
  value <- matrix(NA_real_, nrow(alpha), n, dimnames = dimnames(alpha))
  status <- source <- rep("no_cs", nrow(alpha))
  result <- function(problem = NULL) {
    if (!is.null(problem)) {
      status[components] <- problem
      source[components] <- "unavailable"
    }
    list(lbf_variable = value, status = status, source = source)
  }
  if (!length(components)) return(result())
  b <- fit[["lbf_variable"]]
  if (!is.numeric(b) || !is.matrix(b) || !identical(dim(b), dim(fit$alpha)))
    return(result("invalid_or_missing_lbf_variable"))
  if ((!is.null(colnames(b)) && !identical(colnames(b), m$predictor_name)) ||
      (!is.null(rownames(b)) && !is.null(rownames(fit$alpha)) &&
       !identical(rownames(b), rownames(fit$alpha)))) return(result("lbf_order_mismatch"))
  w <- fit[["pi"]]
  saved <- x[["weighted_mix_prior_weights"]]
  valid <- function(v) {
    is.numeric(v) && length(v) == nrow(m) && all(is.finite(v)) &&
      all(v >= 0) && abs(sum(v) - 1) < 1e-8 &&
      (is.null(names(v)) || identical(names(v), m$predictor_name))
  }
  if (!valid(w) || !valid(saved)) return(result("missing_or_invalid_predictor_prior"))
  classes <- c("additive","recessive","dominant")
  prior <- x[["mix_coding_prior"]][classes]
  if (!is.numeric(prior) || any(!is.finite(prior)) || any(prior < 0) ||
      abs(sum(prior) - 1) > 1e-8) return(result("missing_or_invalid_coding_prior"))
  codes <- match(m$coding, classes)
  expected <- prior[codes] / tabulate(codes, 3L)[codes]
  if (sum(expected) <= 0 || max(abs(w - expected/sum(expected))) > 1e-12 ||
      max(abs(w - saved)) > 1e-12) return(result("predictor_prior_mismatch"))

  # Some versions of SuSiE add sqrt(machine epsilon) to every weight
  # before computing BOTH alpha and the component log BF. Infer the exact
  # convention from the saved arrays. Never invert a PIP or a truncated CS.
  weight <- list(pi = w, pi_plus_eps = w + sqrt(.Machine$double.eps))
  scalar <- fit[["lbf"]]
  if (!is.null(scalar) && (!is.numeric(scalar) || length(scalar) != nrow(alpha)))
    return(result("invalid_component_lbf"))
  # Per-SNP log-sum-exp over at most three coding columns, vectorized.
  lookup <- matrix(NA_integer_, n, 3L)
  lookup[cbind(map, codes)] <- seq_len(nrow(m))
  groups <- lapply(1:3, function(i) which(!is.na(lookup[, i])))
  collapse <- function(joint, v) {
    weighted <- matrix(-Inf, n, 3L)
    snp_mass <- numeric(n)
    for (i in 1:3) {
      j <- groups[[i]]
      k <- lookup[j, i]
      weighted[j, i] <- joint[k]
      snp_mass[j] <- snp_mass[j] + v[k]
    }
    if (any(snp_mass <= 0)) return(NULL)
    peak <- pmax(weighted[, 1], weighted[, 2], weighted[, 3])
    peak + log(rowSums(exp(weighted - peak))) - log(snp_mass)
  }
  for (k in components) {
    source[k] <- "unavailable"
    status[k] <- "nonfinite_lbf"
    if (any(!is.finite(b[k, ])) || (!is.null(scalar) && !is.finite(scalar[k]))) next
    status[k] <- "lbf_alpha_mismatch"
    candidates <- list()
    for (name in names(weight)) {
      v <- weight[[name]]
      joint <- b[k, ] + log(v)
      z <- fc_lse(joint)
      if (max(abs(exp(joint - z) - fit$alpha[k, ])) > 1e-7) next
      if (!is.null(scalar) && abs(z - scalar[k]) > 1e-8) {
        status[k] <- "lbf_normalizer_mismatch"
        next
      }
      candidate <- collapse(joint, v)
      if (is.null(candidate)) {
        status[k] <- "zero_snp_prior"
        next
      }
      candidates[[name]] <- candidate
    }
    if (!length(candidates)) next
    if (length(candidates) > 1L && max(abs(candidates[[1]] - candidates[[2]])) > 1e-7) {
      status[k] <- "ambiguous_prior_convention"
      next
    }
    value[k, ] <- candidates[[1]]
    status[k] <- "ok"
    source[k] <- paste0("lbf_variable_", names(candidates)[1L])
  }
  result()
}

# x is one tissue from em_join_gene(). Supply the dosage matrix on the
# actual fitted donors, or the result of mix_snp_fit on those same donors.
mc18_fit <- function(x, X = NULL, collapsed = NULL) {
  fit <- x$weighted_fit_mix
  a <- x$add_predictor_map
  m <- x$mix_predictor_map
  snps <- as.character(a$snp)
  map <- match(m$snp, snps)
  stopifnot(length(snps) > 0L, !anyNA(snps), !anyDuplicated(snps),
            identical(as.integer(a$predictor_index), seq_along(snps)),
            all(a$coding == "additive"), !anyNA(map),
            setequal(m$snp[m$coding == "additive"], snps),
            all(m$coding %in% c("additive","recessive","dominant")),
            !anyDuplicated(m[c("snp","coding")]),
            identical(as.integer(m$predictor_index), seq_len(ncol(fit$alpha))),
            is.null(colnames(fit$alpha)) || identical(colnames(fit$alpha), m$predictor_name),
            is.numeric(fit$V), length(fit$V) == nrow(fit$alpha), all(is.finite(fit$V)))
  if (!any(fit$V > 1e-9)) {
    return(list(cs = data.frame(), source = "no_cs", snps = ff_snp_id(snps)))
  }
  if (is.null(collapsed)) {
    stopifnot(identical(colnames(X), snps), nrow(X) == x$n_ind)
    # For diffuse CSs stop LD calculations once failure is certain. An
    # unknown exact minimum here means <= .5, never pass the purity filter.
    collapsed <- mix_snp_fit(fit, map, m$coding, X, early_stop = TRUE)
  }
  z <- collapsed$cs_summary
  stopifnot(nrow(z) > 0L, identical(colnames(collapsed$alpha), snps),
            identical(nrow(collapsed$alpha), nrow(fit$alpha)),
            identical(z$cs, names(collapsed$all_cs)), !anyDuplicated(z$component),
            identical(z$retained, is.finite(z$purity) & z$purity > .5))
  # Guard against passing a collapsed record from another tissue.
  for (k in z$component) {
    s <- numeric(length(snps))
    for (coding in unique(m$coding)) {
      i <- which(m$coding == coding)
      s[map[i]] <- s[map[i]] + fit$alpha[k, i]
    }
    stopifnot(max(abs(s - collapsed$alpha[k, ])) < 1e-8)
  }
  evidence <- mc18_bfs(x, map, collapsed$alpha, z$component)
  collapsed$sets <- list(cs = collapsed$all_cs, cs_index = z$component,
                         purity = data.frame(min.abs.corr = z$purity, row.names = z$cs))
  collapsed$lbf_variable <- evidence$lbf_variable
  ids <- ff_snp_id(snps)
  if (anyDuplicated(ids)) stop("Duplicate biological SNP after allele normalization")
  cs <- sem_cs(collapsed)
  cs$component <- as.integer(cs$component)
  cs$lead_snp <- ids[cs$lead_index]
  cs$lead_alpha <- collapsed$alpha[cbind(cs$component, cs$lead_index)]
  cs$lead_tied <- vapply(seq_len(nrow(cs)), function(i)
    sum(collapsed$alpha[cs$component[i], ] == cs$lead_alpha[i]) > 1L, logical(1))
  cs$members <- vapply(collapsed$all_cs, function(j) paste(ids[j], collapse = ";"), "")
  cs$converged <- isTRUE(fit$converged)
  cs$lbf_status <- evidence$status[cs$component]
  list(cs = cs, snps = ids, alpha = collapsed$alpha, lbf_variable = collapsed$lbf_variable,
       source = evidence$source[cs$component])
}

# Reuse the original matching and H0-H4 code. The frozen helpers refer to
# the second arm as "slider". Translate those labels before exporting.
mc18_region <- function(gene, tissue, x, mix, locus, min_purity = NULL) {
  if (!is.null(min_purity) && !isTRUE(min_purity == .5))
    stop("Supported scopes are all reported and purity > 0.5")
  a <- ff_details(ff_extract(x, "additive", min_purity))
  stopifnot(a$status == "ok", a$n == x$n_ind, identical(a$snps, mix$snps))
  b <- mix$cs
  src <- mix$source
  if (!is.null(min_purity) && nrow(b)) {
    keep <- is.finite(b$purity) & b$purity > min_purity
    b <- b[keep, , drop = FALSE]
    src <- src[keep]
  }
  tab <- ff_classify(a$cs, b)
  if (nrow(tab)) {
    tab$members <- tab$lead_index <- NULL
    rownames(tab) <- NULL
  }
  alpha <- lbf <- matrix(NA_real_, nrow(tab), length(a$snps))
  for (arm in c("additive", "slider")) {
    j <- which(tab$model == arm)
    if (!length(j)) next
    f <- if (arm == "additive") a$fit else mix
    alpha[j, ] <- f$alpha[tab$component[j], , drop = FALSE]
    ok <- j[tab$lbf_status[j] == "ok"]
    if (length(ok)) lbf[ok, ] <- f$lbf_variable[tab$component[ok], , drop = FALSE]
  }
  audit <- data.frame(gene, tissue, method = "mix", locus, status = "comparable",
    sample_check = "counts_match_ids_unavailable", n_samples = a$n,
    n_common_snps = length(a$snps), n_additive = nrow(a$cs), n_mix = nrow(b),
    n_matched_cs = sum(tab$model == "slider" & tab$class == "shared"),
    n_lbf_unavailable = sum(tab$lbf_status != "ok"),
    n_mix_lbf_unavailable = sum(b$lbf_status != "ok"),
    mix_bf_source = if (nrow(b)) paste(unique(src), collapse = ",") else "no_cs")
  list(gene = gene, tissue = tissue, method = "mix", locus = locus, snps = a$snps,
       signals = tab, alpha = alpha, tested = matrix(TRUE, nrow(tab), length(a$snps)),
       lbf = lbf, audit = audit)
}

mc18_analyze <- function(gene, tissue, x, mix, locus, gwas, min_purity = NULL,
                         config = list(), label = TRUE) {
  region <- mc18_region(gene, tissue, x, mix, locus, min_purity)
  results <- fc_analyze(region, gwas, config)
  lapply(c(list(regions = region$audit), results), function(z) {
    z <- as.data.frame(z)
    names(z) <- gsub("slider", "mix", names(z), fixed = TRUE)
    if ("model" %in% names(z)) z$model[z$model == "slider"] <- "mix"
    z$scope <- if (is.null(min_purity)) "all_reported" else "purity_gt_0.5"
    if (!label) z$gene <- z$tissue <- NULL
    z
  })
}
