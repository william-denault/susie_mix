# Rscript --vanilla script/analysis_slider_npmle_unimod/tests/test_followup_enrichment.R
source("script/analysis_slider_npmle_unimod/followup_enrichment.R")
data.table::setDTthreads(1L)
near <- function(x, expected) length(x) == length(expected) && all(abs(x - expected) < 1e-10)

# Two shared signals in different orders and a third, additional Slider CS.
s <- data.frame(model = c("slider", "additive", "additive", "slider", "slider"),
  cs = c("L2", "L1", "L2", "L1", "L3"), lead_snp = c("c", "a", "c", "b", "d"),
  lead_tied = FALSE, class = c(rep("shared", 4), "non_overlapping"),
  pair = c(2L, 1L, 2L, 1L, NA), changed_lead = c(FALSE, TRUE, FALSE, TRUE, NA),
  additional = 1:5 == 5, clean_additional = 1:5 == 5,
  jaccard = c(1, 0.5, 1, 0.5, NA), degree = c(1, 1, 1, 1, 0))
region <- list(method = "npmle", gene = "GENE", tissue = "Blood", locus = "chr1:1",
  signals = s, snps = letters[1:4], tested = matrix(TRUE, 5, 4),
  alpha = rbind(c(.05, .15, .75, .05), c(.7, .2, .06, .04), c(.1, .1, .7, .1),
                c(.15, .65, .1, .1), c(.01, .01, .01, .97)))
assays <- list(open = c(0, 1, 0, 1), measured = c(0, 1, NA, 1),
               missing_lead = c(0, NA, 0, 1), missing = rep(NA_real_, 4),
               phyloP = c(-1, 2, 0, 0))
out <- fe_analyze(region, assays)
p <- subset(out$enrichment_pairs, changed_lead)
x <- subset(out$enrichment_signals, annotation == "missing")
stopifnot(nrow(p) == length(assays), all(p$additive_cs == "L1"), all(p$slider_cs == "L1"),
          # The fourth SNP still contributes to the change even outside this CS.
          near(p$delta_A[1], .75 - .24), near(p$delta_lead[1], 1),
          is.na(p$delta_A[2]), near(p$delta_score[2], .75 / .9 - .24 / .94),
          is.na(p$delta_score[3]), is.na(p$delta_lead[3]),
          all(x$n_annotated == 0), all(x$mass == 0), all(is.na(x$score)), all(is.na(x$background)),
          near(p$delta_A[5], .55 + 2 * .45),
          inherits(try(fe_analyze(region, assays, list(binary_annotations = "phyloP")), silent = TRUE), "try-error"))

# A new signal, a split overlap and an unavailable baseline share no paired rows.
single <- function(kind, region) {
  region$gene <- kind
  region$signals <- s[5, , drop = FALSE]
  region$signals$class <- kind
  region$signals$degree <- as.integer(kind == "unmatched_overlap")
  region$signals$additional <- region$signals$clean_additional <- kind != "unpaired"
  region$tested <- region$tested[5, , drop = FALSE]
  region$alpha <- region$alpha[5, , drop = FALSE]
  if (kind == "unpaired") {
    region$tested[1, 1] <- FALSE
    region$alpha[1, ] <- c(NA, .1, .1, .8)
  }
  fe_analyze(region, assays["open"])
}
unpaired <- single("unpaired", region)
stopifnot(is.null(unpaired$enrichment_pairs),
          near(unpaired$enrichment_signals$background, 2 / 3),
          near(unpaired$enrichment_signals$full_A, .9),
          identical(names(fe_summarize(unpaired)), "enrichment_summary"))

region$tissue <- "Liver"   # second tissue from the same locus
second <- fe_analyze(region, assays["open"])
region$locus <- "chr2:1"
region$gene <- "OTHER"
third <- fe_analyze(region, list(open = 1 - assays$open))
region$method <- "unimodal"
region$signals$lead_tied[2] <- TRUE
region$signals$changed_lead[c(2, 4)] <- NA
tied <- fe_analyze(region, assays["open"])
extra <- list(single("new", region), single("unmatched_overlap", region), unpaired)
blocks <- c(list(out, second, third, tied), extra)
tables <- lapply(names(out), function(k) data.table::rbindlist(lapply(blocks, "[[", k)))
names(tables) <- names(out)
config <- list(bootstrap = 250L, seed = 56L)
summary1 <- fe_summarize(tables, config)
stopifnot(identical(summary1, fe_summarize(tables, config)))
means <- summary1$enrichment_summary
dc <- summary1$enrichment_contrasts
all_rows <- dc[method == "npmle" & annotation == "open" & tissue == "All tissues"]
change <- all_rows[contrast == "paired_changed_lead"]
stopifnot(nrow(change) == 1L, change$n_left == 3, change$n_loci_left == 2,
          near(change$delta_A, .51 / 3), near(change$delta_A_low, -.51), near(change$delta_A_high, .51),
          change$n_lead_gain == 2L, change$n_lead_loss == 1L, change$n_lead_equal == 0L,
          near(change$delta_lead, 1 / 3),
          all(is.na(dc[tissue != "All tissues", delta_A_low])),
          all(is.na(means[annotation == "phyloP", fold])),
          near(means[model == "slider" & annotation == "open" & method == "npmle" &
                      tissue == "Blood" & stratum == "additional", fold], .98 / .5),
          near(all_rows[contrast == "additional_vs_shared", delta_excess], (.98 - (.75 + .2) / 2) / 3),
          near(all_rows[contrast == "extra_disjoint_vs_shared_within_region", delta_A], (.98 - (.75 + .2) / 2) / 3),
          nrow(dc[method == "unimodal" & contrast == "paired_changed_lead"]) == 0L,
          dc[method == "unimodal" & tissue == "All tissues" & contrast == "paired_shared", n_lead_left] == 1L,
          all(c("new_vs_shared", "unmatched_overlap_vs_shared") %in% dc$contrast),
          means[method == "npmle" & model == "slider" & stratum == "all" &
                  annotation == "open" & tissue == "All tissues", n] == 10L,
          means[method == "npmle" & model == "slider" & stratum == "comparable" &
                  annotation == "open" & tissue == "All tissues", n] == 9L)
cat("PASS enrichment scores, matched leads, sparse assays, strata and locus bootstrap\n")
