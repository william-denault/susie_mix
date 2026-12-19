# All reported CS leads with an estimated slider, across all fitted gene-tissue pairs.
# Uses the scatterplot data from output/lead_effect_vs_slider_RStudio.R.
# From the susie_mix project on RCC, with no refitting or reads of gene files:
# source("script/analysis/slider_lead_direction.R")
# x <- slider_lead_direction(lead_effects)  # or slider_lead_direction(prior = "unimodal")
# x$overall
# x$by_tissue
# x$by_magnitude
#
# For g + delta * I(g == 1), beta * delta is the departure from the homozygote
# midpoint. Here we compare signs of marginal posterior means only. Their
# product need not equal the joint posterior mean of the departure.
slider_lead_direction <- function(data = NULL, prior = c("unimodal", "npmle"),
                                  cutoff = 0.05) {
  if (is.null(data)) {
    path <- file.path("~", paste0("slider_lead_effects_", match.arg(prior), ".rds"))
    if (!file.exists(path)) stop("Missing lead cache ", path, ". Supply lead_effects instead.")
    data <- readRDS(path)$data
  }
  fields <- c("tissue", "beta", "lead_delta_mean", "lead_delta_forced", "lead_lfsr")
  stopifnot(all(fields %in% names(data)), length(cutoff) == 1L,
            is.finite(cutoff), cutoff > 0, cutoff <= 1)
  d <- as.data.frame(data)[fields]
  if (anyNA(d$lead_delta_forced)) stop("Missing forced-zero indicator.")
  d <- d[!d$lead_delta_forced, , drop = FALSE]
  if (!nrow(d)) stop("No unforced leads.")
  if (any(!is.finite(d$beta)) || any(!is.finite(d$lead_delta_mean)))
    stop("Incomplete lead cache. Check beta and lead_delta_mean.")
  if (anyNA(d$tissue) || anyNA(d$lead_lfsr)) stop("Missing tissue or lead lfsr.")
  d$delta <- d$lead_delta_mean
  groups <- list(all = d, highlighted = d[d$lead_lfsr < cutoff, , drop = FALSE])
  pct <- function(x) if (length(x)) 100 * mean(x) else NA_real_
  rho <- function(b, z) {
    if (length(unique(b)) < 2L || length(unique(z)) < 2L) return(NA_real_)
    cor(b, z, method = "spearman")
  }
  summarise <- function(x, group, tissue) {
    b <- x$beta
    z <- x$delta
    pos <- b > 0
    neg <- b < 0
    # Exact zero estimates have no sign. Keep them for magnitude summaries.
    signed <- b != 0 & z != 0
    data.frame(group, tissue, n = length(b), n_signed = sum(signed),
               same_sign_pct = pct(sign(b[signed]) == sign(z[signed])),
               delta_pos_pct_if_beta_pos = pct(z[pos & signed] > 0),
               delta_pos_pct_if_beta_neg = pct(z[neg & signed] > 0),
               rho_abs = rho(abs(b), abs(z)),
               rho_abs_beta_pos = rho(abs(b[pos]), abs(z[pos])),
               rho_abs_beta_neg = rho(abs(b[neg]), abs(z[neg])))
  }
  stack <- function(groups, fun) {
    out <- do.call(rbind, lapply(names(groups), function(g) fun(groups[[g]], g)))
    rownames(out) <- NULL
    out
  }
  overall <- stack(groups, function(x, g) summarise(x, g, "Pooled"))
  by_tissue <- stack(groups, function(x, g) {
    stack(split(x, x$tissue, drop = TRUE), function(y, t) summarise(y, g, t))
  })
  # Shared decile boundaries from all unforced leads. Check curved trends
  # and changes in spread that a single rank correlation could miss.
  breaks <- unique(quantile(abs(d$beta), 0:10 / 10, names = FALSE))
  by_magnitude <- NULL
  if (length(breaks) > 1L) {
    by_magnitude <- stack(groups, function(x, g) {
      bin <- cut(abs(x$beta), breaks, include.lowest = TRUE, labels = FALSE)
      stack(split(x, bin), function(y, k) {
        q <- quantile(abs(y$delta), c(.25, .5, .75), names = FALSE)
        data.frame(group = g, bin = as.integer(k), n = nrow(y),
                   median_abs_beta = median(abs(y$beta)),
                   q25_abs_delta = q[1], median_abs_delta = q[2], q75_abs_delta = q[3])
      })
    })
  }
  list(overall = overall, by_tissue = by_tissue, by_magnitude = by_magnitude,
       lead_lfsr_cutoff = cutoff)
}
