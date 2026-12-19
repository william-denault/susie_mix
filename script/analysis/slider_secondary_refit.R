#!/usr/bin/env Rscript
# From the susie_mix root on RCC, using the existing frozen scan and PLINK.
#   source("script/analysis/slider_secondary_refit.R")
#   slider_secondary_refit()         # SULT1C2, Breast, both priors
#   slider_secondary_refit("full")   # all 1 -> 2 targets from pairs.csv
# Or run Rscript --vanilla script/analysis/slider_secondary_refit.R pilot|full|test
#
# Four cold fits use the same phenotype, SNPs, priors and numerical settings.
# Only the SNPs allowed a free delta change. Never assume component L1 is primary.
# The all-additive refit is a within-engine control for the archived SuSiE 1.0 fit.
# The target SNP sets were selected on these data. Treat results as descriptive.
#
# Each submission prints a fresh subfolder under output/slider_secondary_refit.
# refits.csv reports both lead PIPs, LD, CS recovery and expected log likelihood
# for each fit. R means replicated and A means additional. A match uses shared
# SNPs between two high-purity sets. both_leads also requires both original leads.
# In summary.csv the "any" rows use all target pairs in that subset. Other rows
# require R lfsr below the named threshold and A lfsr at or above it.
# eligible requires disjoint target sets, at least one R SNP with estimable delta,
# and an R match with no overlap of A in the all-additive refit. rescued counts eligible pairs
# where freeing only R recovers both targets with every matched A SNP additive.
# only_when_r_free also requires failure of the reverse (A-only) control.
# unique_with_free_a excludes a trivial reverse control with no estimable A SNP.
# no_forcing requires every target SNP to pass the genotype-count filter.
# low_ld means the two original leads have within-sample dosage r-squared < 0.2.

sr_runtime <- function(scripts = "script/analysis") {
  e <- new.env(parent = globalenv())
  sys.source(file.path(scripts, "slider_stability.R"), envir = e)
  for (f in c("slider_em_utils.R", "agreement_functions.R", "model_comparison_functions.R"))
    sys.source(file.path(e$runtime, f), envir = e)
  e
}

# Use the fitter's own forced-additive mechanism before model initialization.
# This private function copy does not alter the installed package or the scan.
sr_fitter <- function(allow) {
  force(allow)
  fun <- susieRSlidePrior::susie
  engine <- get("susie_workhorse", environment(fun))
  restricted <- function(data, params) {
    ids <- colnames(data$X)
    stopifnot(!is.null(ids), all(allow %in% ids), is.logical(data$forced),
              length(data$forced) == length(ids), !is.null(data$delta_prior))
    data$forced <- data$forced | !(ids %in% allow)
    engine(data, params)
  }
  environment(fun) <- list2env(list(susie_workhorse = restricted), parent = environment(fun))
  fun
}

# Assign refitted sets to the two original targets one-to-one, prioritizing
# nonempty overlaps, then total Jaccard as in 02_agreement.R.
sr_score <- function(fit, target, leads, e) {
  cs <- e$sem_cs(fit)
  keep <- which(cs$purity > 0.5)
  sets <- fit$sets$cs[keep]
  J <- matrix(0, 2L, length(sets))
  for (i in 1:2) for (j in seq_along(sets))
    J[i,j] <- length(intersect(target[[i]], sets[[j]])) / length(union(target[[i]], sets[[j]]))
  ij <- e$sem_maximum_assignment((J > 0) * (3 + J))
  hit <- lead_hit <- logical(2)
  jac <- numeric(2)
  add_forced <- NA
  for (k in seq_len(nrow(ij))) {
    i <- ij[k,1]; j <- ij[k,2]
    hit[i] <- TRUE
    lead_hit[i] <- leads[i] %in% sets[[j]]
    jac[i] <- J[i,j]
    if (i == 2L) add_forced <- all(fit$delta_forced[sets[[j]]])
  }
  data.frame(n_hp = length(sets), both = all(hit), both_leads = all(lead_hit),
             any_a_overlap = any(J[2,] > 0),
             r_match = hit[1], a_match = hit[2], r_jaccard = jac[1], a_jaccard = jac[2],
             a_set_all_forced = add_forced, r_pip = unname(fit$pip[leads[1]]),
             a_pip = unname(fit$pip[leads[2]]), expected_loglik = e$sem_likelihood_metric(fit))
}

sr_compare <- function(row, X, y, prior, settings, old, e) {
  ids <- colnames(X)
  labs <- c(row$replicated_cs, row$additional_cs)
  leads <- match(c(row$replicated_lead_snp, row$additional_lead_snp), ids)
  ref <- e$sem_cs_rows(old, NULL, row$gene, row$tissue, list(high_purity = .5))
  ii <- match(labs, ref$cs)
  stopifnot(!anyNA(leads), !anyNA(ii), length(unique(ii)) == 2L,
            sum(ref$purity > .5) == 2L, all(ref$purity[ii] > .5),
            all(ref$lead_index[ii] == leads),
            max(abs(ref$cs_lfsr[ii] - c(row$replicated_lfsr, row$additional_lfsr))) < 1e-7)
  target <- old$sets$cs[ii]
  R <- target[[1]]; A <- target[[2]]
  shared <- length(intersect(R, A))
  masks <- list(full = ids, additive = character(), replicated = ids[R], additional = ids[A])
  score <- lapply(masks, function(allow) {
    set.seed(settings$seed)
    f <- e$em_fit(X, y, prior, settings, warm = NULL, fit_fun = sr_fitter(allow))
    forced <- old$delta_forced | !(ids %in% allow)
    stopifnot(identical(colnames(f$alpha), ids), all(f$delta_forced == forced),
              all(f$delta[,forced,drop = FALSE] == 0))
    if (length(allow) == length(ids)) {
      # Verify a full replay before interpreting the three restricted models.
      stopifnot(max(abs(old$pip - f$pip)) < 1e-6,
                abs(tail(old$elbo, 1) - tail(f$elbo, 1)) < 1e-6)
    }
    sr_score(f, target, leads, e)
  })
  stopifnot(score$full$both, score$full$both_leads)
  # Primary rescue requires an additional set whose SNPs are all additive.
  # Flag overlapping targets separately. A low-purity baseline overlap can
  # also reflect a pre-existing signal crossing the purity threshold.
  r <- score$replicated
  eligible <- shared == 0L && any(!old$delta_forced[R]) &&
              score$additive$r_match && !score$additive$any_a_overlap
  rescue <- eligible && r$both && isTRUE(r$a_set_all_forced)
  info <- data.frame(n = nrow(X), n_snps = ncol(X), shared_snps = shared,
                     lead_r2 = cor(X[,leads[1]], X[,leads[2]])^2,
                     r_free = sum(!old$delta_forced[R]), a_free = sum(!old$delta_forced[A]),
                     no_forcing = !any(old$delta_forced[c(R,A)]),
                     eligible = eligible, rescue = rescue,
                     rescue_unique = rescue && !score$additional$both,
                     rescue_leads = rescue && r$both_leads,
                     strict_recovery = rescue && r$both_leads && !score$additional$any_a_overlap &&
                       score$additional$r_match && any(!old$delta_forced[A]),
                     a_pip_gain = r$a_pip - score$additive$a_pip)
  wide <- do.call(cbind, unname(Map(function(z, nm) {
    names(z) <- paste0(nm, "_", names(z))
    z
  }, score, names(score))))
  cbind(row, info, wide)
}

sr_gene <- function(rows, m, cov, e) {
  input <- e$get_inputs(m, rows, cov)
  ans <- list()
  for (method in unique(rows$method)) {
    z <- e$read_obj(file.path(e$current, method, "iteration_001/results",
                              sprintf("gene_%06d.rds", rows$index[1])))
    stopifnot(isTRUE(z$complete), z$method == method, z$index == rows$index[1],
              z$gene == rows$gene[1], identical(unname(z$input_md5), unname(input$md5)))
    s <- z$settings
    for (i in which(rows$method == method)) {
      row <- rows[i,]
      t <- row$tissue
      v <- z$tissues[[t]]
      old <- v$fit_slide_prior
      ph <- e$ia_pheno(input$cov[input$cov$SMTS == t,,drop = FALSE],
                       rownames(input$geno), s$min_samples)
      stopifnot(ph$status == "ok", identical(ph$ids, as.character(v$sample_ids)))
      X <- input$geno[ph$ids,,drop = FALSE]
      sx <- colSums(X)
      X <- X[,sx >= s$min_n_rec & colSums(X*X) - sx^2/nrow(X) > 0,drop = FALSE]
      prior <- e$spe_prior(m$priors[[method]], t)
      stopifnot(identical(colnames(X), v$snps), identical(colnames(X), colnames(old$alpha)),
                all(cbind(colSums(X==0), colSums(X==1), colSums(X==2)) ==
                      old$genotype_counts[,as.character(0:2),drop = FALSE]),
                isTRUE(all.equal(as.numeric(old$delta_prior), prior, tolerance = 1e-10)))
      message(method, " ", row$gene, " / ", t)
      ans[[i]] <- sr_compare(row, X, ph$y, prior, s, old, e)
    }
  }
  do.call(rbind, ans)
}

sr_worker <- function(out) {
  e <- sr_runtime(out)
  m <- e$scan_manifest()
  cov <- e$setup_worker(m)
  d <- readRDS(file.path(out, "plan.rds"))
  d <- d[d$shard == as.integer(Sys.getenv("SLURM_ARRAY_TASK_ID")),,drop = FALSE]
  d$index <- m$genes$index[match(d$gene, m$genes$gene)]
  stopifnot(nrow(d) > 0L, !anyNA(d$index))
  failed <- character()
  for (rows in split(d, d$index)) {
    part <- file.path(out, sprintf("part_%04d.rds", min(rows$id)))
    if (file.exists(part)) next
    result <- tryCatch(sr_gene(rows, m, cov, e), error=identity)
    if (inherits(result, "error")) {
      failed <- c(failed, rows$gene[1])
      message("Failed ", rows$gene[1], "   ", conditionMessage(result))
    } else e$rds(result, part)
  }
  if (length(failed)) stop("Failed genes: ", paste(failed, collapse=", "))
}

sr_summarize <- function(x) {
  blocks <- list()
  for (method in unique(x$method)) {
    d <- x[x$method == method,]
    for (scope in c("all", "no_baseline_overlap", "no_forcing", "low_ld", "strict_subset")) {
      b <- switch(scope, all = d, no_baseline_overlap = d[d$additional_overlap == "None",],
                  no_forcing = d[d$no_forcing,], low_ld = d[d$lead_r2 < .2,],
                  strict_subset = d[d$additional_overlap == "None" & d$no_forcing & d$lead_r2 < .2,])
      for (cutoff in c(NA_real_, .05, .10)) {
        z <- if (is.na(cutoff)) b else b[b$replicated_lfsr < cutoff & b$additional_lfsr >= cutoff,]
        n <- sum(z$eligible)
        blocks[[length(blocks)+1L]] <- data.frame(
          method, scope, replicated_only_lfsr = if (is.na(cutoff)) "any" else format(cutoff, nsmall = 2),
          tested = nrow(z), already_additive = sum(z$additive_both), eligible = n,
          rescued = sum(z$rescue), pct_eligible = if (n) 100*sum(z$rescue)/n else NA_real_,
          also_has_both_leads = sum(z$rescue_leads),
          only_when_r_free = sum(z$rescue_unique),
          strict_recovery = sum(z$strict_recovery),
          unique_with_free_a = sum(z$rescue_unique & z$a_free > 0))
      }
    }
  }
  do.call(rbind, blocks)
}

sr_collect <- function(out) {
  d <- readRDS(file.path(out, "plan.rds"))
  files <- list.files(out, "^part_[0-9]+[.]rds$", full.names = TRUE)
  x <- do.call(rbind, lapply(files, readRDS))
  if (!length(files) || anyDuplicated(x$id) || !setequal(x$id, d$id))
    stop("Incomplete array. Inspect ", out, " logs. Missing target IDs: ",
         paste(setdiff(d$id, x$id), collapse = ", "))
  x <- x[order(x$id),]
  y <- sr_summarize(x)
  write.csv(x, file.path(out, "refits.csv"), row.names = FALSE)
  write.csv(y, file.path(out, "summary.csv"), row.names = FALSE)
  print(y, row.names = FALSE)
}

# Local plumbing test only. A synthetic non-additive primary and additive
# secondary allow us to verify the masks, matched assignments and control PIPs.
sr_test <- function(scripts = "script/analysis") {
  e <- sr_runtime(scripts)
  e$load_runtime()
  set.seed(22)
  X <- matrix(rbinom(100 * 24, 2, .37), 100)
  colnames(X) <- paste0("s", 1:24)
  y <- 2*(X[,1] + .85*(X[,1] == 1)) + .3*X[,2] + rnorm(100, sd = .6)
  s <- e$spe_settings()
  s$L <- 2L
  s$max_iter <- 100L
  prior <- rep(1/17, 17)
  set.seed(s$seed)
  old <- suppressMessages(e$em_fit(X, y, prior, s))
  ref <- e$sem_cs_rows(old, NULL, "sim", "sim", list(high_purity = .5))
  j <- match(1:2, ref$lead_index)
  stopifnot(!anyNA(j))
  d <- data.frame(method = "synthetic", gene = "sim", tissue = "sim",
                  replicated_cs = ref$cs[j[1]], additional_cs = ref$cs[j[2]],
                  replicated_lead_snp = "s1", additional_lead_snp = "s2",
                  replicated_lfsr = ref$cs_lfsr[j[1]], additional_lfsr = ref$cs_lfsr[j[2]],
                  additional_overlap = "None")
  res <- suppressMessages(sr_compare(d, X, y, prior, s, old, e))
  add <- suppressMessages(susieRSlidePrior::susie(
    X, y, L = s$L, delta = 0, standardize = s$standardize,
    estimate_prior_method = s$estimate_prior_method, tol = s$tol, max_iter = s$max_iter))
  stopifnot(max(abs(add$pip[1:2] - c(res$additive_r_pip, res$additive_a_pip))) < 1e-6,
            res$replicated_a_set_all_forced, res$replicated_both_leads,
            res$rescue_unique, res$a_pip_gain > .5, !res$full_a_set_all_forced,
            res$strict_recovery, nrow(sr_summarize(res)) == 15L)
  message(sprintf(paste("Synthetic test passed. Secondary lead PIP was %.4f under additivity,",
                        "%.4f with delta free only at R and %.4f with delta free only at A."),
                  res$additive_a_pip, res$replicated_a_pip, res$additional_a_pip))
  invisible(res)
}

sr_plan <- function(mode, pairs, shards) {
  fields <- c("method", "gene", "tissue", "replicated_cs", "additional_cs",
              "replicated_lead_snp", "additional_lead_snp", "replicated_lfsr",
              "additional_lfsr", "additional_overlap")
  d <- read.csv(pairs, stringsAsFactors = FALSE, na.strings = "")[fields]
  stopifnot(nrow(d) > 0L, !anyNA(d), !anyDuplicated(d[c("method","gene","tissue")]),
            all(d$replicated_cs != d$additional_cs), setequal(d$method, c("npmle","unimodal")),
            all(is.finite(d$replicated_lfsr)), all(is.finite(d$additional_lfsr)),
            all(d$additional_overlap %in% c("None", "Low only", "High")))
  if (mode == "pilot") {
    d <- d[d$gene == "SULT1C2" & d$tissue == "Breast",]
    if (nrow(d) != 2L) stop("Expected SULT1C2 Breast for both priors in pairs.csv")
  }
  d$id <- seq_len(nrow(d))
  d$shard <- 1L + (match(d$gene, unique(d$gene)) - 1L) %% shards
  d
}

slider_secondary_refit <- function(mode = c("pilot", "full", "test"),
                                   pairs = "output/slider_secondary_signals/pairs.csv",
                                   shards = 32L, parallel_jobs = 8L,
                                   scripts = "script/analysis") {
  mode <- match.arg(mode)
  if (mode == "test") return(sr_test(scripts))
  stopifnot(shards > 0, shards == as.integer(shards), parallel_jobs > 0,
            parallel_jobs == as.integer(parallel_jobs))
  d <- sr_plan(mode, pairs, shards)
  if (!nzchar(Sys.which("sbatch")) || !file.exists("slider_fit_npmle_unimod/current/manifest.rds"))
    stop("Run the pilot or full analysis from susie_mix on RCC with Slurm available.")
  root <- "output/slider_secondary_refit"
  dir.create(root, recursive = TRUE, showWarnings = FALSE)
  out <- tempfile(paste0(mode, "_"), tmpdir = root)
  stopifnot(dir.create(out, mode = "0700"))
  out <- normalizePath(out)
  saveRDS(d, file.path(out, "plan.rds"))
  script <- file.path(out, "refit.R")
  stopifnot(file.copy(file.path(scripts, "slider_secondary_refit.R"), script),
            file.copy(file.path(scripts, "slider_stability.R"), out))
  runner <- file.path(out, "run.sh")
  writeLines(c("#!/usr/bin/env bash", "set -eo pipefail", "umask 077",
               "module load R/4.2.0", "module load gsl", "unset R_LIBS R_LIBS_USER",
               "export R_LIBS_USER=/nonexistent/slider_fixed_prior_library",
               "export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 BLIS_NUM_THREADS=1",
               "export OMP_THREAD_LIMIT=1 RCPP_PARALLEL_NUM_THREADS=1",
               'if [[ -n "$SLURM_TMPDIR" ]]; then export TMPDIR="$SLURM_TMPDIR"; fi',
               'export SCAN_JOB_MEMORY_MIB="$SLURM_MEM_PER_NODE"',
               'export SCAN_PLINK_MEMORY_MIB=$((SLURM_MEM_PER_NODE * 3 / 4))',
               'export SUSIE_MIX_PROJECT_DIR="$PWD"',
               paste("exec Rscript --vanilla", shQuote(script), '"$1"', shQuote(out))), runner)
  submit <- function(stage, opts) {
    args <- c("--parsable", "--account=pi-dfreedman", "--partition=caslake", "--qos=caslake",
              "--cpus-per-task=1", "--mem=24G", "--time=12:00:00",
              paste0("--job-name=sr_", stage), paste0("--chdir=", getwd()),
              paste0("--output=", out, "/", stage, "_%A_%a.log"), opts, runner, stage)
    reply <- system2("sbatch", shQuote(args), stdout = TRUE)
    job <- sub(";.*", "", tail(reply, 1))
    if (!is.null(attr(reply, "status")) || length(job) != 1L || !grepl("^[0-9]+$", job))
      stop("Slurm submission failed for ", stage)
    message(stage, " job ", job)
    job
  }
  n <- max(d$shard)
  message(nrow(d), " target pairs. Output in ", out)
  job <- submit("worker", sprintf("--array=1-%d%%%d", n, min(n, parallel_jobs)))
  submit("collect", paste0("--dependency=afterany:", job))
  invisible(out)
}

if (sys.nframe() == 0L) {
  args <- commandArgs(TRUE)
  mode <- if (length(args)) args[1] else "pilot"
  if (mode == "worker") sr_worker(args[2]) else if (mode == "collect") sr_collect(args[2]) else
    slider_secondary_refit(mode)
}
