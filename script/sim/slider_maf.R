#!/usr/bin/env Rscript
# From susie_mix: Rscript --vanilla script/sim/slider_maf.R 6
# Each target frequency gets the same number of genotype draws. Never replace
# draws that fail QC or have a genotype class too small to estimate delta.
source("script/sim/single_snp_direction.R")

maf_settings <- function() {
  engine <- stress_engine()
  s <- engine$spe_settings()
  s$L <- 1L
  s$max_iter <- 100L
  s$tol <- 1e-4
  tab <- read.csv("script/sim/data/direction_priors.csv")
  tissue <- "Blood Vessel"
  n <- unique(tab$donors[tab$tissue == tissue])
  stopifnot(length(n) == 1L, n == 450, s$min_obs == 5, s$estimate_prior_method == "EM")
  priors <- c("npmle", "unimodal")
  w <- setNames(lapply(priors, function(p) engine$spe_prior(tab[tab$method == p, ], tissue)), priors)
  grid <- one_snp_grid(10, c(.025, .10, .20, .40, .60), c(-1, 0, 1, -.25, .25, -.5, .5))
  list(engine = engine, s = s, w = w, n = n, tissue = tissue, grid = grid[grid$beta != 0, ])
}

maf_block <- function(i, p, seed, cfg) {
  s <- cfg$s
  set.seed(seed + i)
  x <- matrix(as.numeric(rbinom(866L, 2, p)), ncol = 1L,
              dimnames = list(paste0("D", seq_len(866L)), "causal"))
  qc <- cfg$engine$ia_qc(x, s$min_maf, s$hwe_thresh)$audit
  g <- x[seq_len(cfg$n), 1]
  if (qc$flipped_to_minor) g <- 2 - g
  k <- tabulate(g + 1L, 3L)
  ok <- qc$passed_global_qc && sum(g) >= s$min_n_rec && min(k) >= s$min_obs
  audit <- data.frame(rep = i, maf = p, global_maf = qc$maf_global,
                      flipped = qc$flipped_to_minor, global_pass = qc$passed_global_qc,
                      counted_af = mean(g) / 2, n0 = k[1], n1 = k[2], n2 = k[3], eligible = ok)
  if (!ok) return(list(audit = audit, fits = NULL))
  # The original generator resets to the same seed. Only enter it when the
  # very first draw passed. True signs refer to the post-QC allele.
  z <- one_snp_replicate(i, cfg$tissue, cfg$n, p, .15, cfg$grid, cfg$w,
                         cfg$engine, s, seed)
  stopifnot(all(z$n0 == k[1] & z$n1 == k[2] & z$n2 == k[3]))
  z$cs <- as.logical(z$cs)
  list(audit = audit, fits = z)
}

slider_maf <- function(workers = 1L, reps = 100L, seed = 12031L,
                       freq = c(.05, .075, .10, .125, .15, .20, .32, .40, .50),
                       out = "output/slider_maf", resume = TRUE) {
  stopifnot(all(freq > 0 & freq <= .5), !anyDuplicated(freq), length(freq) > 0,
            reps > 0, workers >= 1, reps == as.integer(reps))
  dir.create(file.path(out, "draws"), recursive = TRUE, showWarnings = FALSE)
  cfg <- maf_settings()
  inputs <- list(seed = seed, n = cfg$n, grid = cfg$grid, weights = cfg$w, settings = cfg$s,
                 files = tools::md5sum(c("script/sim/slider_maf.R",
                     "script/sim/single_snp_direction.R", "script/sim/slider_direction_stress.R")),
                 runtime = cfg$engine$functions_md5, R = R.version.string)
  if (workers > 1L) {
    cl <- parallel::makePSOCKcluster(workers)
    on.exit(parallel::stopCluster(cl), add = TRUE)
    parallel::clusterEvalQ(cl, {
      source("script/sim/slider_maf.R")
      .maf_config <- maf_settings()
      NULL
    })
  }
  run <- function(p) {
    file <- file.path(out, "draws", paste0("maf_", p, ".rds"))
    if (resume && file.exists(file)) {
      x <- readRDS(file)
      if (identical(x$inputs, inputs) && nrow(x$audit) == reps &&
          all(x$audit$maf == p)) return(x)
    }
    if (workers > 1L) {
      # Send only the replicate and frequency to the initialized workers.
      work <- function(i, p, seed) maf_block(i, p, seed, .maf_config)
      environment(work) <- globalenv()
      a <- parallel::parLapplyLB(cl, seq_len(reps), work, p = p, seed = seed, chunk.size = 1L)
    } else a <- lapply(seq_len(reps), maf_block, p = p, seed = seed, cfg = cfg)
    x <- list(inputs = inputs, audit = do.call(rbind, lapply(a, "[[", "audit")),
              fits = do.call(rbind, lapply(a, "[[", "fits")))
    stopifnot(NROW(x$fits) == sum(x$audit$eligible) * nrow(cfg$grid) * 4L)
    saveRDS(x, file)
    message("MAF ", p, "   ", sum(x$audit$eligible), "/", reps, " eligible draws")
    x
  }
  res <- lapply(freq, run)
  audit <- do.call(rbind, lapply(res, "[[", "audit"))
  fits <- do.call(rbind, lapply(res, "[[", "fits"))
  write.csv(audit, file.path(out, "eligibility.csv"), row.names = FALSE)
  saveRDS(fits, file.path(out, "trials.rds"))
  writeLines(c(capture.output(str(inputs)), capture.output(sessionInfo())), file.path(out, "run.txt"))
  invisible(list(audit = audit, fits = fits))
}

if (sys.nframe() == 0L) {
  args <- commandArgs(trailingOnly = TRUE)
  slider_maf(workers = if (length(args)) as.integer(args[1]) else 1L)
}
