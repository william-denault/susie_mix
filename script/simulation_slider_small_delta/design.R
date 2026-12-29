# Monte Carlo design. Edit here before starting a new run.
sd_settings <- function(mode = "full", profile = "previous") {
  stopifnot(mode %in% c("pilot","full","test"), profile %in% c("gtex","previous","uniform"))
  s <- list(mode=mode, profile=profile, n_rep=switch(mode, full=400L, pilot=2L, test=2L),
       seed=1000000L, n=500L, min_obs=5L, K=1:4, pve=c(.10,.20,.30,.40),
       magnitudes=c(.05,.10,.20,.35,.50), mixed=TRUE, mix=TRUE,
       L=10L, max_iter=1000L, tol=if (profile=="gtex") 1e-5 else 1e-3,
       standardize=profile!="gtex",
       estimate_prior_method=if (profile!="gtex") "optim" else "EM")
  if (profile == "uniform") {
    s$mix_magnitudes <- s$magnitudes  # preserve the original mixed phenotypes
    s$magnitudes <- c(s$magnitudes, .75, 1)
    s$slider_prior <- "uniform_17"
    s$mix_prior <- "uniform_per_retained_column"
  }
  s
}

sd_design <- function(s) {
  stopifnot(all(s$magnitudes>0 & s$magnitudes<=1), all(s$pve>0 & s$pve<1),
            all(s$K %in% 1:4), length(s$magnitudes) >= max(s$K))
  original <- if (is.null(s$mix_magnitudes)) s$magnitudes else s$mix_magnitudes
  grid <- expand.grid(k=s$K, magnitude=original, pve=s$pve,
                      KEEP.OUT.ATTRS=FALSE, stringsAsFactors=FALSE)
  # In mixed scenarios each of the k causal SNPs has a different nonzero |delta|.
  if (s$mixed) grid <- rbind(grid, transform(subset(grid,k>1 & magnitude==s$magnitudes[1]),
                                             magnitude=NA_real_))
  # Append cells so the fit seeds and cell IDs of the prior run stay paired.
  extra <- setdiff(s$magnitudes, original)
  if (length(extra)) grid <- rbind(grid, expand.grid(k=s$K,magnitude=extra,pve=s$pve,
                                           KEEP.OUT.ATTRS=FALSE,stringsAsFactors=FALSE))
  grid$scenario <- ifelse(is.na(grid$magnitude),"mixed",sprintf("%.2f",grid$magnitude))
  grid$cell <- seq_len(nrow(grid))
  if (s$mode %in% c("pilot","test"))
    grid <- subset(grid, pve == .20 & ((scenario=="mixed" & k==4) |
              (k %in% c(1,4) & magnitude %in% c(.05,.50,extra))))
  rownames(grid) <- NULL
  grid
}

sd_priors <- function(path) {
  x <- read.csv(path, stringsAsFactors=FALSE)
  w <- as.matrix(x[sprintf("w_%02d",1:17)])
  stopifnot(all(x$method=="npmle"), nrow(x)==22L, !anyDuplicated(x$tissue),
            !any(x$tissue %in% c("Ovary","Prostate","Testis","Uterus","Vagina")),
            all(is.finite(w)), all(w>=0), all(abs(rowSums(w)-1)<1e-8))
  rownames(w) <- x$tissue
  w/rowSums(w)
}

# Reuse donors, SNPs, effect signs, delta signs, noise and prior within a seed.
# Use independent signs for beta and delta. Mirror delta signs across consecutive
# seeds to balance each absolute effect size without generating any null effect.
sd_draw <- function(g, rep_id, s) {
  K <- max(s$K)
  if (length(g$eligible)<K) stop("Fewer than K eligible SNPs in this locus.")
  set.seed(s$seed + 10000L + rep_id)
  snps <- g$eligible[sample.int(length(g$eligible),K)]
  b <- sample(c(-1,1),K,replace=TRUE)
  noise <- rnorm(nrow(g$X))
  pair <- ceiling(rep_id/2)
  set.seed(s$seed + 20000L + pair)
  signs <- sample(c(-1,1),K,replace=TRUE) * if (rep_id%%2L) 1 else -1
  mixed_grid <- if (is.null(s$mix_magnitudes)) s$magnitudes else s$mix_magnitudes
  mix <- sample(mixed_grid,K,replace=FALSE)
  list(snps=snps, b=b, noise=noise, signs=signs, mix=mix)
}

sd_simulate <- function(X, draw, cell) {
  i <- seq_len(cell$k)
  j <- draw$snps[i]
  mag <- if (is.na(cell$magnitude)) draw$mix[i] else rep(cell$magnitude,cell$k)
  delta <- mag * draw$signs[i]
  b <- draw$b[i]
  G <- X[,j,drop=FALSE]
  Z <- scale(G + sweep(1*(G==1), 2, delta, "*"))
  u <- drop(Z %*% b)
  v <- var(u)
  if (!is.finite(v) || v < 1e-12) return(NULL)  # exact cancellation in LD
  signal <- sqrt(cell$pve/v)*u
  stopifnot(all(delta!=0),abs(var(signal)-cell$pve)<1e-8)
  y <- signal + sqrt(1-cell$pve)*draw$noise
  list(y=y, truth=j, delta=delta, beta_sign=b, maf=pmin(colMeans(G)/2,1-colMeans(G)/2))
}
