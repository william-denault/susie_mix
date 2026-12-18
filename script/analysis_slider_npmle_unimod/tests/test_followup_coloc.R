# From project root, Rscript --vanilla script/analysis_slider_npmle_unimod/tests/test_followup_coloc.R
source("script/analysis_slider_npmle_unimod/followup_coloc.R")
stopifnot(requireNamespace("data.table", quietly = TRUE))
data.table::setDTthreads(1L)
p <- 120L
ids <- paste0("chr1_", seq_len(p) * 100L, "_A_G_b38")
spike <- function(i, x = 25) replace(rep(-2, p), i, x)
gwas <- function(i, b) data.frame(gene = "GENE", trait = "trait", signal = i, snp = ids, lbf = b)
region <- function(a, s, extra = NULL) {
  mat <- rbind(a, s, extra)
  lead <- apply(mat, 1, which.max)
  n <- nrow(mat)
  cs <- data.frame(model = c("additive", rep("slider", n - 1L)),
    cs = c("L3", "L1", "L7")[seq_len(n)], class = c("shared", "shared", "non_overlapping")[seq_len(n)],
    lead_snp = ids[lead], lead_tied = FALSE, pair = c(1L, 1L, NA_integer_)[seq_len(n)],
    additional = seq_len(n) > 2, clean_additional = seq_len(n) > 2,
    changed_lead = c(rep(lead[1] != lead[2], 2L), NA)[seq_len(n)])
  list(gene = "GENE", tissue = "Blood", method = "npmle", locus = "chr1_1",
       snps = ids, signals = cs, lbf = mat, alpha = exp(mat - apply(mat, 1, fc_lse)),
       tested = matrix(TRUE, n, p))
}
cfg <- list(p1 = 1e-4, p2 = 2e-4, p12 = 5e-6)
a <- spike(10:11, c(25, 24))
s <- spike(10:11, c(24, 25))
g1 <- gwas("g1", spike(10:11, 24))
g2 <- gwas("g2", spike(60, 26))
g3 <- gwas("g3", spike(10:11, c(25, 20)))
g <- rbind(g1, g2, g3)
z <- region(a, s, spike(60))
res <- fc_analyze(z, fc_prepare_gwas(g[nrow(g):1, ]), cfg)
x <- res$coloc_pairs
y <- res$coloc_changes
stopifnot(nrow(x) == 9, nrow(y) == 6, all(x$status == "ok"),
          all(abs(rowSums(x[, c("H0","H1","H2","H3","H4")]) - 1) < 1e-10))

# Independent exact enumeration over every ordered two-SNP configuration.
joint <- outer(exp(a), exp(g1$lbf))
manual <- c(1, cfg$p1 * sum(exp(a)), cfg$p2 * sum(exp(g1$lbf)),
            cfg$p1 * cfg$p2 * sum(joint[row(joint) != col(joint)]),
            cfg$p12 * sum(diag(joint)))
row <- x[signal == "g1" & model == "additive"]
observed <- unlist(row[, c("H0", "H1", "H2", "H3", "H4")])
stopifnot(max(abs(observed - manual/sum(manual))) < 1e-12,
          abs(row$top_pp - max(diag(joint))/sum(diag(joint))) < 1e-12)
if (requireNamespace("coloc", quietly = TRUE)) {
  ref <- coloc::coloc.bf_bf(setNames(a, ids), setNames(g1$lbf, ids), p1 = cfg$p1,
                             p2 = cfg$p2, p12 = cfg$p12, trim_by_posterior = FALSE)
  pp <- unlist(as.data.frame(ref$summary)[1, paste0("PP.H", 0:4, ".abf")])
  stopifnot(max(abs(observed - pp)) < 1e-12)
  message("Checked H0 to H4 against coloc::coloc.bf_bf")
}

# A lead change need not imply a switch conditional on H4. A different
# component can win for the same fixed GWAS signal.
sw <- y[comparison == "matched" & signal == "g1"]
win <- y[comparison == "best_per_gwas_signal" & signal == "g2"]
stopifnot(sw$switched, sw$supported_switch, sw$follows_both_leads, sw$changed_lead,
          sw$additive_top_snp == ids[10], sw$slider_top_snp == ids[11],
          abs(sw$slider_top_pp_under_additive - row$runner_up_pp) < 1e-12,
          !y[comparison == "matched" & signal == "g3", switched],
          win$additional, win$slider_class == "non_overlapping", !win$same_pair,
          win$transition == "gain", win$slider_cs == "L7")
summary <- fc_summarize(res, cfg)
stopifnot(summary$coloc_summary[group == "clean_additional", n] == 3,
          summary$coloc_summary[group == "extra_disjoint", n] == 3,
          summary$coloc_summary[group == "shared" & model == "additive", n] == 3,
          summary$coloc_change_summary[group == "all" & comparison == "matched", supported_switches] == 1L,
          summary$coloc_change_summary[group == "all" & comparison == "best_per_gwas_signal", gain] == 1L,
          all(summary$coloc_switches$switched))
up <- fc_analyze(region(spike(1), spike(60)), g2)$coloc_changes
down <- fc_analyze(region(spike(60), spike(1)), g2)$coloc_changes
stopifnot(all(up$transition == "gain"), all(down$transition == "loss"),
          all(abs(up$delta_H4 + down$delta_H4) < 1e-10))

# Losing posterior mass is assessed against original SNP universes.
low <- fc_analyze(z, g3[-11, ])$coloc_pairs
flipped <- transform(g1, snp = sub("_A_G_", "_G_A_", snp))
legacy <- transform(flipped, snp_reverse = g1$snp)
ambiguous <- z
ambiguous$snps[1] <- legacy$snp[10]
stopifnot(all(low$status[1:2] == "low_eqtl_mass"), low$status[3] == "ok",
          all(is.na(low$H4[1:2])),
          all(fc_analyze(z, flipped)$coloc_pairs$status == "insufficient_snps"),
          all(fc_analyze(z, legacy)$coloc_pairs$status == "ok"),
          all(fc_analyze(ambiguous, legacy)$coloc_pairs$status == "low_gwas_mass"),
          all(fc_analyze(z, g1[1:99, ])$coloc_pairs$status == "insufficient_snps"))
bad <- z
bad$lbf[1, ] <- NA_real_
discard <- fc_analyze(bad, g)
stopifnot(all(discard$coloc_pairs[model == "additive", status] == "missing_eqtl_lbf"),
          all(discard$coloc_changes$transition == "unassessed"),
          nrow(fc_summarize(discard)$coloc_switches) == 0L,
          inherits(try(fc_prepare_gwas(rbind(g, g[1, ])), silent = TRUE), "try-error"))

# A reported zero-CS additive fit permits a new Slider CS but no paired delta.
new <- z
new$signals <- transform(z$signals[2:3, ], class = "new", pair = NA_integer_,
                         additional = TRUE, clean_additional = TRUE, changed_lead = NA)
for (k in c("alpha", "tested", "lbf")) new[[k]] <- z[[k]][2:3, ]
only <- fc_analyze(new, g)
stopifnot(is.null(only$coloc_changes), fc_summarize(only)$coloc_summary[group == "new", n] == 6L)
unpaired <- region(a, s)
unpaired$signals <- transform(unpaired$signals, class = "unpaired", pair = NA_integer_)
unpaired$tested[1, 11] <- FALSE
unpaired$alpha[1, ] <- as.numeric(seq_len(p) == 10)
unc <- fc_analyze(unpaired, g3)
stopifnot(is.null(unc$coloc_changes), all(unc$coloc_pairs$n_common == c(119L, 120L)))

# Exact ties on SNPs and component-selection ties do not become switches.
tied <- region(spike(10:11), s, s)
tied$signals$lead_tied[1] <- TRUE
out <- fc_analyze(tied, g1)
stopifnot(out$coloc_pairs$n_top[1] == 2L, is.na(out$coloc_pairs$top_snp[1]),
          all(is.na(out$coloc_changes$switched)), all(is.na(out$coloc_changes$changed_lead)),
          out$coloc_changes$status[2] == "tied_components")
sharp <- fc_analyze(region(spike(10, 1200), spike(10, 1100)), gwas("peak", spike(10, 1200)))
stopifnot(all(sharp$coloc_pairs$H4 > .999), all(is.finite(sharp$coloc_pairs$H3)))
cat("PASS: H0-H4, H4 SNP switches, matched and best components, stratified changes, coverage and ties.\n")
