# Run from project root with Rscript --vanilla.
source("script/generate_summary/susie_mix/mix_snp.R")
fails <- function(x) stopifnot(inherits(try(x, silent = TRUE), "try-error"))
near <- function(x, y) isTRUE(all.equal(as.numeric(x), as.numeric(y), tolerance = 1e-12))
X <- cbind(A = 0:2, B = 2:0, C = c(1, 2, 1))
map <- c(1L, 2L, 3L, 1L, 1L)
coding <- c(rep("additive", 3), "recessive", "dominant")
raw <- list(alpha = rbind(c(.47, .435, .049, .03, .016),
                          c(.20, 0, .8, 0, 0),
                          c(0, 1, 0, 0, 0)), V = c(1, .5, 1e-10))
fit <- mix_snp_fit(raw, map, coding, X, details = TRUE)
# Before collapsing, the first 95% prefix has three SNPs. Afterward A+B
# suffice. The second active CS fails LD. The third effect is inactive.
stopifnot(identical(sort(map[order(-raw$alpha[1, ])[1:3]]), 1:3),
          identical(fit$all_cs, list(L1 = 1:2, L2 = c(1L, 3L))),
          identical(fit$sets$cs, list(L1 = 1:2)), identical(fit$sets$cs_index, 1L),
          near(fit$sets$coverage, .951), near(fit$sets$purity$min.abs.corr, 1),
          near(fit$cs_summary$purity, c(1, 0)),
          near(fit$alpha[1, ], c(.516, .435, .049)),
          near(fit$pip, 1 - (1 - c(.516, .435, .049)) * c(.8, 1, .2)),
          near(fit$cs_summary$nonadditive_share[1], .046 / .951),
          near(fit$members$recessive_share[1], .03 / .516),
          near(fit$snps$dominant_share[1], .016 / .716),
          identical(fit$snps$n_cs, c(1L, 1L, 0L)),
          !fit$snps$has_dominant[3])
reorder <- c(3, 5, 2, 1, 4)
b <- raw
b$alpha <- b$alpha[, reorder]
stopifnot(identical(fit, mix_snp_fit(b, map[reorder], coding[reorder], X, details = TRUE)))
b <- raw
b$alpha[2, ] <- b$alpha[1, ]
dup <- mix_snp_fit(b, map, coding, X)
stopifnot(length(dup$all_cs) == 1, near(dup$pip, 1 - (1 - fit$alpha[1, ])^2))
b$V[] <- 0
zero <- mix_snp_fit(b, map, coding, X, details = TRUE)
stopifnot(!length(zero$sets$cs), !nrow(zero$cs_summary), !nrow(zero$members),
          all(zero$pip == 0), all(is.na(zero$snps$additive_share)))
single <- mix_snp_fit(list(alpha = matrix(1), V = 1), 2L, "dominant", X, details = TRUE)
stopifnot(near(single$pip, c(0,1,0)), single$members$dominant_share == 1,
          single$cs_summary$purity == 1)
fails(mix_snp_fit(raw, map, rep("additive", 5), X))
fails(mix_snp_fit(raw, map + 1, coding, X))
fails(mix_snp_fit(raw, map, c("other", coding[-1]), X))
fails(mix_snp_fit(list(alpha = raw$alpha/2, V = raw$V), map, coding, X))
track <- c(C = NA, B = 0, A = 1)
bins <- mix_pip_counts(fit, zero, track)
stopifnot(sum(bins$tested) == 6, sum(bins$measured) == 4, sum(bins$hits) == 2,
          sum(bins$tested[bins$lower == 0]) == 3)
fails(mix_pip_counts(fit, zero, c(A = 2)))
ov <- mix_cs_overlap(fit$sets$cs, list(R = c(1, 1), S = c(2, 3)))
stopifnot(ov$counts$mix_overlapping == 1, ov$counts$reference_overlapping == 2,
          near(ov$pairs$jaccard, c(.5, 1/3)), !nrow(mix_cs_overlap(list(), list())$pairs))
set.seed(16)
wide <- matrix(rnorm(30 * 141), 30)
u <- list(alpha = matrix(rep(1/141, 141), 1), V = 1)
full <- mix_snp_fit(u, 1:141, rep("additive", 141), wide)
fast <- mix_snp_fit(u, 1:141, rep("additive", 141), wide, early_stop = TRUE)
stopifnot(near(full$cs_summary$purity, min(abs(cor(wide[, full$all_cs[[1]]])))),
          is.na(fast$cs_summary$purity), !fast$cs_summary$retained,
          identical(full$sets, fast$sets))
if (requireNamespace("susieR", quietly = TRUE)) {
  g <- matrix(1 * rbinom(500, 2, .4), 100, 5)
  fit <- susieR::susie(cbind(g, g == 2, g >= 1), g[,3] * 5 + rnorm(100), L = 4)
  f <- mix_snp_fit(fit, rep(1:5, 3), rep(c("additive", "recessive", "dominant"),
                                         each = 5), g)
  fit$alpha <- f$alpha
  stopifnot(near(f$pip, susieR::susie_get_pip(fit)), 3 %in% unlist(f$sets$cs))
  message("Cross-checked PIPs with susieR ", packageVersion("susieR"))
}
message("SNP-level MIX tests passed.")
