# Pooled full-alpha shift for changed leads minus the shift for unchanged leads.
# One row in enrichment_pairs.csv represents a matched pair for one annotation.
er_lead_difference <- function(file, B = 1000L, seed = 1729L) {
  if (!file.exists(file)) return(data.frame())
  if (!is.numeric(B) || length(B) != 1L || !is.finite(B) || B < 0 ||
      B > .Machine$integer.max || B != floor(B)) stop("B must be a nonnegative integer.")
  if (!is.numeric(seed) || length(seed) != 1L || !is.finite(seed) ||
      abs(seed) > .Machine$integer.max || seed != floor(seed)) stop("Invalid bootstrap seed.")

  # Read only the five needed columns even when the full CSV contains millions of rows.
  fields <- c("method", "annotation", "locus", "changed_lead", "delta_A")
  header <- names(utils::read.csv(file, nrows = 0L, check.names = FALSE))
  bad <- fields[vapply(fields, function(k) sum(header == k) != 1L, logical(1))]
  if (length(bad)) stop("Missing or duplicated pair columns: ", paste(bad, collapse = ", "))
  if (requireNamespace("data.table", quietly = TRUE)) {
    x <- data.table::fread(file = file, select = fields, data.table = FALSE,
       colClasses = list(character = fields[1:4], numeric = "delta_A"), na.strings = c("", "NA"))
  } else {
    classes <- rep("NULL", length(header))
    classes[match(fields, header)] <- c(rep("character", 4L), "numeric")
    x <- utils::read.csv(file, colClasses = classes, na.strings = c("", "NA"),
                         stringsAsFactors = FALSE, check.names = FALSE)
  }
  if (!nrow(x)) return(data.frame())
  if (!is.numeric(x$delta_A)) stop("Expected numeric delta_A in the pair table.")
  for (k in c("method", "annotation", "locus")) {
    if (anyNA(x[[k]]) || any(!nzchar(x[[k]]))) stop("Missing ", k, " in the pair table.")
  }
  labels <- c("TRUE", "T", "1", "FALSE", "F", "0")
  flag <- match(toupper(x$changed_lead), labels)
  if (any(is.na(flag) & !is.na(x$changed_lead))) stop("Invalid changed_lead label.")
  x$changed_lead <- flag <= 3L
  rm(flag)

  # Keep all observed method-annotation combinations, including sparse assays with
  # no fully measured pairs. Ties and missing full shifts supply no observations.
  groups <- split(seq_len(nrow(x)), list(x$method, x$annotation), drop = TRUE, lex.order = TRUE)
  usable <- !is.na(x$changed_lead) & is.finite(x$delta_A)
  previous <- get0(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  on.exit({
    if (is.null(previous)) rm(".Random.seed", envir = .GlobalEnv)
    else assign(".Random.seed", previous, envir = .GlobalEnv)
  })
  set.seed(seed)
  rows <- lapply(unname(groups), function(i) {
    j <- i[usable[i]]
    changed <- x$changed_lead[j]
    delta <- x$delta_A[j]
    # Each pair contributes equally to its group mean. A sampled locus carries
    # every contributing gene, tissue and signal in both groups together.
    totals <- rowsum(cbind(delta * changed, changed, delta * !changed, !changed), x$locus[j])
    n_changed <- sum(changed)
    n_same <- length(j) - n_changed
    loci_changed <- sum(totals[, 2L] > 0)
    loci_same <- sum(totals[, 4L] > 0)
    left <- if (n_changed) mean(delta[changed]) else NA_real_
    right <- if (n_same) mean(delta[!changed]) else NA_real_
    ci <- c(NA_real_, NA_real_)
    valid <- 0L
    n <- nrow(totals)
    if (B > 0L && n_changed && n_same) {
      # A single vector of locus counts per draw avoids a loci-by-B matrix.
      draws <- vapply(seq_len(B), function(b) {
        weights <- tabulate(sample.int(n, n, replace = TRUE), nbins = n)
        s <- crossprod(weights, totals)
        if (s[2L] == 0 || s[4L] == 0) return(NA_real_)
        s[1L] / s[2L] - s[3L] / s[4L]
      }, numeric(1))
      draws <- draws[is.finite(draws)]
      valid <- length(draws)
      if (min(loci_changed, loci_same) >= 2L && valid >= 0.9 * B)
        ci <- stats::quantile(draws, c(.025, .975), names = FALSE)
    }
    data.frame(method = x$method[i[1L]], annotation = x$annotation[i[1L]],
               changed = left, same = right, difference = left - right, low = ci[1L], high = ci[2L],
               n_changed = n_changed, n_same = n_same, loci_changed = loci_changed,
               loci_same = loci_same, valid_draws = valid, stringsAsFactors = FALSE)
  })
  do.call(rbind, rows)
}
