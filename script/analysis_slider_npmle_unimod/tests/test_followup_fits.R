# Run from the project root, using only the deployed runtime and base R.
source("slider_fit_npmle_unimod/runtime/slider_em_utils.R")
source("slider_fit_npmle_unimod/runtime/agreement_functions.R")
source("script/analysis_slider_npmle_unimod/followup_fits.R")

ids <- paste0("chr1_", 101:105, "_A_C_b38")
stopifnot(identical(ff_snp_id(paste0(ids, "_A")), ids))
for (bad in c(NA_character_, "rs10", "chr1_0_A_C_b38", "chr1_1_A_A_b38",
              "chr1_2_A_T_b37", "chr1_3_A_C_b38_G")) {
  stopifnot(inherits(try(ff_snp_id(bad), silent = TRUE), "try-error"))
}
fit <- function(alpha, cs, purity, slider = FALSE, ord = seq_along(ids)) {
  # Use different SNP orders, a nonuniform prior and nonconsecutive components.
  alpha <- alpha[, ord, drop = FALSE]
  colnames(alpha) <- paste0(ids[ord], if (slider) "_C" else "_A")
  w <- (1:5)[ord] / 15
  ell <- as.integer(sub("L", "", names(cs)))
  x <- list(alpha = alpha, pi = w, lbf_variable = sweep(log(alpha), 2, log(w), "-") + 8,
    lbf = rep(8, nrow(alpha)), converged = !slider,
    sets = list(cs = lapply(cs, match, table = ord), cs_index = ell,
                purity = data.frame(min.abs.corr = purity, row.names = names(cs))))
  if (slider) {
    x$delta_method <- "fixed discrete prior"
    x$log_bf_type <- "beta integrated analytically; delta averaged over fixed prior"
  }
  x
}
add <- fit(rbind(rep(.2, 5), c(.65, .30, .02, .02, .01)), list(L2 = 1:2), .5)
sl <- fit(rbind(c(.01, .02, .02, .05, .90), rep(.2, 5), c(.25, .71, .01, .01, .02)),
          list(L3 = 1:2, L1 = 5), c(.95, 1), TRUE, 5:1)
a <- list(susie_add = add, n_ind = 3L,
          add_predictor_map = data.frame(predictor_index = 1:5,
            predictor_name = colnames(add$alpha), snp = colnames(add$alpha)))
b <- list(fit_slide_prior = sl, n = 3L, snps = colnames(sl$alpha),
          sample_ids = letters[1:3], status = "iteration_cap")
region <- function(x = a, y = b, purity = NULL)
  ff_region("Gene", "Blood", "npmle", x, y, "chr1_1", purity)

r <- region()
z <- r$signals
stopifnot(identical(r$snps, ids), identical(z$component, c(2L, 3L, 1L)),
          identical(z$class, c("shared", "shared", "non_overlapping")),
          identical(z$changed_lead, c(TRUE, TRUE, NA)),
          identical(z$clean_additional, c(FALSE, FALSE, TRUE)),
          all(z$lbf_status == "ok"), all(r$tested), !z$converged[2],
          r$audit$sample_check == "counts_match_ids_unavailable",
          all(r$lbf[2, ] == sl$lbf_variable[3, 5:1]),
          all(r$alpha[1, ] == add$alpha[2, ]), r$alpha[2, 5] == .02)

# Count and rematch only after filtering. A missing fit can never imply "new".
high <- region(purity = .5)
stopifnot(all(high$signals$class == "new"), high$audit$n_additive == 0,
          all(high$signals$additional), region(purity = 1)$audit$n_slider == 0)
empty <- b
empty$fit_slide_prior$sets <- list(cs = NULL)
stopifnot(region(y = empty)$signals$class == "lost")
unpaired <- region(NULL)
stopifnot(all(unpaired$signals$class == "unpaired"), is.na(unpaired$audit$n_additive),
          !any(unpaired$signals$additional), !nrow(region(NULL, NULL)$signals))
bad <- a
bad$susie_add$sets <- NULL
stopifnot(region(bad)$audit$additive_status == "invalid_fit")
bad <- a
bad$sample_ids <- letters[2:4]
stopifnot(region(bad)$audit$status == "sample_mismatch")
bad$sample_ids <- letters[1:3]
stopifnot(region(bad)$audit$sample_check == "ids_match")
bad$add_predictor_map$snp[5] <- "chr1_106_A_C_b38_A"
different <- region(bad)
stopifnot(different$audit$status == "snp_mismatch", all(different$signals$class == "unpaired"),
          length(different$snps) == 6L, all(rowSums(different$tested) == 5L),
          all(different$alpha[!different$tested] == 0), all(is.na(different$lbf[!different$tested])))
bad$add_predictor_map$snp[5] <- paste0(ids[1], "_C")
stopifnot(region(bad)$audit$additive_status == "invalid_fit")

# Invalid BF rows are withheld individually, preserving the complete alpha.
bad <- b
bad$fit_slide_prior$lbf_variable[3, 4] <- 100
invalid <- region(y = bad)
stopifnot(invalid$signals$lbf_status[2] == "lbf_alpha_mismatch", all(is.na(invalid$lbf[2, ])),
          all(is.finite(invalid$lbf[3, ])), identical(invalid$alpha, r$alpha))
bad <- b
bad$fit_slide_prior$lbf_variable[1, ] <- sl$lbf_variable[1, ] + 2
stopifnot(region(y = bad)$signals$lbf_status[3] == "lbf_normalizer_mismatch")
bad <- b
bad$fit_slide_prior$delta_method <- "plug-in"
stopifnot(all(is.na(region(y = bad)$lbf[2:3, ])))

# A split is distinguishable from an unmatched disjoint CS, and ties in the
# expression posterior never count as identified changes of lead.
split <- b
split$fit_slide_prior <- fit(rbind(c(.95, .02, .01, .01, .01), c(.01, .96, .01, .01, .01)),
                             list(L1 = 1, L2 = 2), c(1, 1), TRUE, 5:1)
z <- region(y = split)$signals
stopifnot(z$degree[1] == 2, sum(z$class == "unmatched_overlap") == 1,
          z$additional[z$class == "unmatched_overlap"])
tied <- a
tied$susie_add <- fit(matrix(c(.48, .48, .01, .01, .02), 1), list(L1 = 1:2), .9)
z <- region(tied)$signals
stopifnot(z$lead_tied[1], all(is.na(z$changed_lead)))
cat("PASS follow-up fit alignment, component evidence, denominators and matching\n")
