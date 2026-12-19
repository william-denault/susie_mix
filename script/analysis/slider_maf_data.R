# Base R, read-only. One row per reported CS, including forced-zero leads.
# "full" uses the RCC delta summary. "calls" has only lead lfsr < 0.05
# and cannot estimate the fraction called among all leads in a MAF bin.
slider_maf_data <- function(prior = c("npmle", "unimodal"),
                            source = c("auto", "full", "calls"),
                            root = "slider_fit_npmle_unimod/summaries",
                            lead_effects = NULL, use_cache = TRUE) {
  prior <- match.arg(prior)
  source <- match.arg(source)
  full <- file.path(root, prior, "delta_summary.rds")
  folder <- file.path(root, prior, "vs_susie1.0", "plot")
  calls <- file.path(folder, "slider_lead_lfsr_lt_0.05", "selected_cs.csv")
  if (source == "auto") source <- if (file.exists(full)) "full" else "calls"
  if (source == "full") {
    if (!file.exists(full)) stop("Missing ", full)
    s <- readRDS(full)
    if (!isTRUE(s$metadata$progress$complete) || NROW(s$errors))
      stop("Incomplete delta summary or errors in ", full)
    path <- s$metadata$settings$results_root
    if (length(path) && basename(path) != prior) stop("Wrong prior in ", full)
    d <- as.data.frame(s$results)
    if (NROW(s$audit) && !isTRUE(sum(s$audit$n_cs) == nrow(d)))
      stop("CS count disagrees with the fit audit in ", full)
  } else {
    if (!file.exists(calls)) stop("Missing ", calls)
    d <- read.csv(calls, stringsAsFactors = FALSE)
    audit <- file.path(folder, "slider_selection_audit.csv")
    if (file.exists(audit)) {
      a <- read.csv(audit, stringsAsFactors = FALSE)
      if (!isTRUE(a$method == prior) || !isTRUE(a$n_lead_lfsr05 == nrow(d)) ||
          !isTRUE(a$n_delta_errors == 0)) stop("Inconsistent call audit in ", audit)
    }
  }

  id <- c("gene", "tissue", "cs_number")
  lead <- c("component", "lead_snp", "lead_index", "lead_delta_forced")
  estimates <- c("lead_pip", "lead_delta_mean", "lead_lfsr")
  counts <- c("lead_n0", "lead_n1", "lead_n2")
  fields <- c(id, lead, estimates, counts)
  missing <- setdiff(fields, names(d))
  if (length(missing)) stop("Missing lead fields: ", paste(missing, collapse = ", "))
  if (!nrow(d) || anyNA(d[fields]) || anyDuplicated(d[id]) ||
      ("method" %in% names(d) && !all(d$method == prior))) stop("Invalid CS identifiers or prior.")
  d <- d[c(fields, intersect(c("cs", "purity", "lead_alpha", "min_obs"), names(d)))]
  g <- as.matrix(d[counts])
  if (!is.numeric(g) || any(!is.finite(g) | g < 0 | g != floor(g)) || any(rowSums(g) == 0))
    stop("Invalid genotype counts.")
  if (!is.logical(d$lead_delta_forced) || any(abs(d$lead_delta_mean) > 1 + 1e-8) ||
      any(d$lead_lfsr < 0 | d$lead_lfsr > 1 + 1e-8 | d$lead_pip < 0 | d$lead_pip > 1 + 1e-8))
    stop("Invalid lead posterior summaries.")
  if (source == "calls" && any(d$lead_lfsr >= .05 | d$lead_delta_forced))
    stop("Unexpected lead in the 0.05 call export.")

  # The scan orients genotypes to the cohort minor allele before selecting
  # tissue donors. Fold the frequency only. Keep the fitted beta and delta.
  d$prior <- prior
  d$source <- source
  d$n <- rowSums(g)
  d$counted_af <- (d$lead_n1 + 2 * d$lead_n2) / (2 * d$n)
  d$maf <- (d$lead_n1 + 2 * pmin(d$lead_n0, d$lead_n2)) / (2 * d$n)
  d$beta <- NA_real_

  # Never join on the SNP alone. A lead can recur in genes, tissues and CSs.
  match_beta <- function(x) {
    x <- as.data.frame(x)
    required <- c(id, lead, estimates, "beta")
    if (!all(required %in% names(x)) || anyNA(x[id]) || anyDuplicated(x[id]))
      stop("Missing fields or repeated CS in lead_effects.")
    key <- function(z) paste(z$gene, z$tissue, z$cs_number, sep = "\r")
    i <- match(key(d), key(x))
    if (anyNA(i) || !is.numeric(x$beta) || any(!is.finite(x$beta[i])))
      stop("Incomplete beta estimates for these CSs.")
    for (v in lead) if (!isTRUE(all(d[[v]] == x[[v]][i]))) stop("Mismatch in ", v)
    for (v in estimates) if (!isTRUE(all(abs(d[[v]] - x[[v]][i]) < 1e-8))) stop("Mismatch in ", v)
    x$beta[i]
  }
  cache <- file.path(path.expand("~"), paste0("slider_lead_effects_", prior, ".rds"))
  if (!is.null(lead_effects)) {
    d$beta <- match_beta(lead_effects)
  } else if (use_cache && file.exists(cache)) {
    d$beta <- tryCatch({
      saved <- readRDS(cache)
      if (file.exists(full) && !identical(saved$signature, unname(tools::md5sum(full))))
        stop("Cache signature differs from delta_summary.rds.")
      match_beta(saved$data)
    }, error = function(e) {
      warning("Skipping ", cache, ". ", conditionMessage(e), call. = FALSE)
      rep(NA_real_, nrow(d))
    })
  }
  d
}
