# Run with Rscript --vanilla from any working directory. Uses simulated hard calls.
file <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
root <- dirname(dirname(normalizePath(file, mustWork = TRUE)))
source(file.path(root, "fit_models.R"))
source(file.path(root, "design.R"))
print(sd_load_models(bundle = root, setup = TRUE))

set.seed(123)
a <- rbinom(230, 2, .25)
b <- rbinom(230, 2, .33)
X <- cbind(matrix(a, 230, 142), b, matrix(rbinom(230 * 25, 2, .27), 230))
storage.mode(X) <- "double"
colnames(X) <- paste0("s", seq_len(ncol(X)))
y <- 1.2 * (a + .35 * (a == 1)) + .8 * (b - .10 * (b == 1)) + rnorm(230)
prior <- if (file.exists(file.path(root,"profile.txt"))) rep(1/17,17) else
  sd_priors(file.path(root, "npmle.csv"))["Brain", ]

# Perfect proxies force large CSs. Compare the screened calculation to direct
# complete package purities on all coding columns, including MIX duplicates.
small <- sd_fit_models(X, y, prior, list(L = 3L))
full <- sd_fit_models(X, y, prior, list(L = 3L, n_purity = 4096L))
stopifnot(identical(names(small), c("additive","slider","mix")))
for (m in names(small)) {
  f <- small[[m]]
  ref <- full[[m]]
  stopifnot(any(lengths(f$sets$cs) > 100L),
            max(abs(f$pip - ref$pip)) < 1e-8,
            identical(f$sets$cs, ref$sets$cs),
            max(abs(f$sets$purity[,1] - ref$sets$purity[,1])) < 1e-9)
}

# A single zero-LD proxy outside the first block must invalidate a large CS.
stopifnot(sd_exact_min(X, 1:143) < .5)
delta <- seq(-.35, .35, length.out = ncol(X))
Z <- X + sweep(1 * (X == 1), 2, delta, "*")
stopifnot(abs(sd_exact_min(X, 1:142, delta) - min(abs(cor(Z[,1:142])))) < 1e-10)

# Sparse and missing genotype classes force additivity at *predictors*.
# Verify a directly fitted MIX, combining coding probabilities within an effect.
X <- X[, 141:ncol(X)]
X[,1] <- c(rep(1, 40), rep(0, 190))
f <- suppressMessages(sd_fit_models(X, y, prior, list(L = 3L)))
stopifnot(f$slider$delta_forced[1], all(f$slider$delta[,1] == 0))
Z <- cbind(X, X[,-1] == 2, X >= 1)
map <- c(seq_len(ncol(X)), 2:ncol(X), seq_len(ncol(X)))
stopifnot(all(colSums(Z) >= 5), all(colSums(Z == 0) > 0))
direct <- suppressMessages(susieR::susie(Z, y, L = 3, max_iter = 1000L))
active <- direct$V > 1e-9
pip <- vapply(seq_len(ncol(X)), function(j)
  1 - prod(1 - rowSums(direct$alpha[active,map == j,drop = FALSE])), numeric(1))
stopifnot(max(abs(pip - f$mix$pip)) < 1e-8)
message("Passed paired model, biological-SNP mapping and exact purity tests.")
