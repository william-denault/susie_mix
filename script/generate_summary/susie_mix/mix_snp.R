# Base R. Each column of fit$alpha is one SNP / coding pair. Each column
# of X is a biological SNP, encoded as the dosage in the fitted donors.
# map[j] indexes the dosage column corresponding to model predictor j.

mix_min_ld <- function(X, ids, block = 128L, reject_at = -1) {
  if (length(ids) == 1L) return(1)
  # Exact minimum over all pairs. Bound memory even for diffuse sets.
  groups <- split(ids, (seq_along(ids) - 1L) %/% block)
  z <- 1
  for (i in seq_along(groups)) {
    a <- X[, groups[[i]], drop = FALSE]
    for (j in seq_len(i)) {
      b <- if (j == i) a else X[, groups[[j]], drop = FALSE]
      r <- cor(a, b)
      if (any(!is.finite(r))) stop("Undefined dosage LD. Check donors and SNPs.")
      z <- min(z, abs(r))
      if (z == 0) return(0)
      if (z <= reject_at && (i < length(groups) || j < i)) return(NA_real_)
    }
  }
  z
}

mix_coding_summary <- function(mass) {
  colnames(mass) <- c("additive", "recessive", "dominant")
  total <- rowSums(mass)
  share <- mass / ifelse(total > 0, total, NA_real_)
  colnames(share) <- paste0(colnames(mass), "_share")
  colnames(mass) <- paste0(colnames(mass), "_alpha")
  data.frame(alpha = total, mass, share,
             nonadditive_share = share[, 2] + share[, 3], row.names = NULL)
}

mix_snp_fit <- function(fit, map, coding, X, coverage = .95,
                        min_abs_corr = .5, details = FALSE, early_stop = FALSE) {
  a <- fit$alpha
  p <- ncol(X)
  classes <- c("additive", "recessive", "dominant")
  code <- match(tolower(as.character(coding)), classes)
  if (!is.matrix(a) || !is.numeric(a) || !nrow(a) || !ncol(a) ||
      any(!is.finite(a)) || any(a < 0) || any(abs(rowSums(a) - 1) > 1e-7) ||
      length(fit$V) != nrow(a) || any(!is.finite(fit$V)) ||
      any(fit$null_index > 0, na.rm = TRUE))
    stop("Expected normalized single-effect alpha rows with V and no null column.")
  if (!is.matrix(X) || !is.numeric(X) || !p || nrow(X) < 2L ||
      !is.numeric(map) || length(map) != ncol(a) || any(!is.finite(map)) ||
      any(map < 1 | map > p | map != floor(map)) ||
      length(code) != ncol(a) || anyNA(code) || anyDuplicated(map + p * (code - 1)))
    stop("Expected a unique valid SNP index and coding per model column.")
  if (length(coverage) != 1L || !is.finite(coverage) || coverage <= 0 || coverage > 1 ||
      length(min_abs_corr) != 1L || !is.finite(min_abs_corr) ||
      min_abs_corr < 0 || min_abs_corr > 1) stop("Invalid coverage or purity cutoff.")
  snp <- colnames(X)
  if (is.null(snp)) snp <- as.character(seq_len(p))
  if (anyNA(snp) || any(snp == "") || anyDuplicated(snp)) stop("Invalid SNP names.")

  # Collapse within each effect, before sorting, truncating or taking products.
  # A coding absent after QC contributes zero. No redistribution across SNPs.
  lookup <- matrix(NA_integer_, p, 3L, dimnames = list(NULL, classes))
  lookup[cbind(map, code)] <- seq_along(map)
  alpha <- matrix(0, nrow(a), p, dimnames = list(NULL, snp))
  for (k in seq_along(classes)) {
    j <- which(!is.na(lookup[, k]))
    alpha[, j] <- alpha[, j, drop = FALSE] + a[, lookup[j, k], drop = FALSE]
  }
  active <- which(fit$V > 1e-9)
  log_out <- log1p(-pmin(alpha[active, , drop = FALSE], 1))
  pip <- setNames(-expm1(colSums(log_out)), snp)
  all_cs <- list()
  id <- integer()
  for (l in active) {
    q <- alpha[l, ]
    j <- order(-q, seq_len(p))
    n <- match(TRUE, cumsum(q[j]) >= coverage, nomatch = sum(q > 0))
    selected <- sort(j[seq_len(n)])
    if (any(vapply(all_cs, identical, logical(1), selected))) next
    all_cs[[paste0("L", l)]] <- selected
    id <- c(id, l)
  }
  # Retain duplicate components for marginal PIPs, but count an identical
  # SNP set only once in the CS summaries, using its first active component.
  data <- vector("list", length(id))
  per_snp <- vector("list", length(id))
  for (i in seq_along(id)) {
    l <- id[i]
    j <- all_cs[[i]]
    lead <- j[which.max(alpha[l, j])]
    purity <- mix_min_ld(X, j, reject_at = if (early_stop) min_abs_corr else -1)
    m <- matrix(a[l, as.vector(lookup[j, , drop = FALSE])], ncol = 3L)
    m[is.na(m)] <- 0
    info <- data.frame(cs = names(all_cs)[i], component = l, purity = purity,
                       retained = is.finite(purity) && purity > min_abs_corr)
    data[[i]] <- cbind(info, n_snps = length(j), lead = snp[lead],
                       lead_pip = unname(pip[lead]), mix_coding_summary(t(colSums(m))))
    if (details) {
      per_snp[[i]] <- cbind(info[rep(1, length(j)), ],
                            snp = snp[j], pip = unname(pip[j]), is_lead = j == lead,
                            mix_coding_summary(m))
    }
  }
  cs <- do.call(rbind, data)
  if (!length(id)) cs <- cbind(
    data.frame(cs = character(), component = integer(), purity = numeric(),
               retained = logical(), n_snps = integer(), lead = character(),
               lead_pip = numeric()), mix_coding_summary(matrix(numeric(), 0, 3)))
  rownames(cs) <- NULL
  keep <- which(cs$retained)
  purity <- data.frame(min.abs.corr = cs$purity[keep], row.names = cs$cs[keep])
  sets <- list(cs = all_cs[keep], cs_index = id[keep], purity = purity,
               coverage = cs$alpha[keep], requested_coverage = coverage)
  out <- list(alpha = alpha, pip = pip, V = fit$V, sigma2 = fit$sigma2,
              elbo = fit$elbo, niter = fit$niter, converged = fit$converged,
              sets = sets, all_cs = all_cs, cs_summary = cs)
  if (details) {
    out$members <- do.call(rbind, per_snp)
    if (!length(id)) out$members <- cbind(cs[, 1:4],
      data.frame(snp = character(), pip = numeric(), is_lead = logical()), cs[, -(1:7)])
    rownames(out$members) <- NULL
    # All tested SNPs, including those outside any CS. Summed alpha is an
    # expected count across active components and can exceed one. PIP cannot.
    mass <- matrix(colSums(a[active, , drop = FALSE])[as.vector(lookup)], ncol = 3L)
    mass[is.na(mass)] <- 0
    available <- !is.na(lookup)
    colnames(available) <- paste0("has_", classes)
    out$snps <- data.frame(snp = snp, pip = unname(pip),
                           n_cs = tabulate(as.integer(unlist(sets$cs)), nbins = p),
                           available, mix_coding_summary(mass))
  }
  out
}

# Both inputs must use the same identifier system (e.g. full variant names).
# Every intersecting pair is shown. Do not equate number of pairs with number
# of distinct overlapping sets. Distinct counts are returned separately.
mix_cs_overlap <- function(mix, reference) {
  normalize <- function(sets) {
    if (!length(sets)) return(list())
    if (!is.list(sets)) stop("Supply a list of SNP sets.")
    if (is.null(names(sets))) names(sets) <- paste0("L", seq_along(sets))
    if (anyNA(names(sets)) || any(names(sets) == "") || anyDuplicated(names(sets)))
      stop("Set labels must be distinct.")
    lapply(sets, function(ids) {
      if (!length(ids) || anyNA(ids) || any(ids == "")) stop("Invalid set members.")
      unique(as.character(ids))
    })
  }
  mix <- normalize(mix)
  reference <- normalize(reference)
  pairs <- data.frame(mix_cs = character(), reference_cs = character(),
                      shared = integer(), jaccard = numeric())
  for (a in names(mix)) for (b in names(reference)) {
    k <- length(intersect(mix[[a]], reference[[b]]))
    if (k) pairs <- rbind(pairs, data.frame(mix_cs = a, reference_cs = b, shared = k,
        jaccard = k / (length(mix[[a]]) + length(reference[[b]]) - k)))
  }
  list(counts = data.frame(n_mix = length(mix), n_reference = length(reference),
                           mix_overlapping = length(unique(pairs$mix_cs)),
                           reference_overlapping = length(unique(pairs$reference_cs))),
       pairs = pairs)
}

# A named binary annotation vector. An absent or NA value means unmeasured.
# Index with the full SNP names used by X. No CS selection for background.
mix_pip_counts <- function(mix, reference, annotation) {
  snps <- names(mix$pip)
  if (!length(snps) || anyDuplicated(snps) ||
      !identical(snps, names(reference$pip)) ||
      is.null(names(annotation)) || anyDuplicated(names(annotation)) ||
      anyNA(names(annotation)) || any(!nzchar(names(annotation))))
    stop("Expected common ordered SNPs and unique annotation identifiers.")
  x <- annotation[match(snps, names(annotation))]
  if (!(is.logical(x) || is.numeric(x)) || any(!is.na(x) & !x %in% 0:1))
    stop("Expected a binary annotation or NA.")
  edges <- c(0, .001, .01, .1, .5, .9, 1)
  count <- function(model, pip) {
    if (any(!is.finite(pip)) || any(pip < 0 | pip > 1)) stop("Invalid SNP PIP.")
    bin <- findInterval(pip, edges)
    data.frame(model, lower = edges, upper = c(edges[-1], 1),
               tested = tabulate(bin, length(edges)),
               measured = tabulate(bin[!is.na(x)], length(edges)),
               hits = tabulate(bin[which(x == 1)], length(edges)))
  }
  rbind(count("mix", mix$pip), count("additive", reference$pip))
}
