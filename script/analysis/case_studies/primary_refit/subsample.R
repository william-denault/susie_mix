# Optional CYP4F11 sensitivity. Each draw compares two models on the same
# thyroid donors. Only the number of donors mimics the smaller tissues.
# The full thyroid prior and the global genotype coding and QC stay fixed.
sub_tags <- c(primary = "chr19_15934939_G_A_b38_G",
              secondary = "chr19_15917047_A_T_b38_A",
              partner = "chr19_15941423_C_T_b38_C",
              other = "chr19_15923904_A_G_b38_A")

sub_design <- function(g, s, ids = NULL) {
  cov <- g$cov[g$cov$SMTS == "Thyroid", , drop = FALSE]
  if (!is.null(ids)) cov <- cov[cov$SUBJID %in% ids, , drop = FALSE]
  # Recompute both rank transformations and the sex adjustment for each draw.
  ph <- g$ia_pheno(cov, rownames(g$X), s$min_samples)
  if (ph$status != "ok") return(list(status = ph$status))
  stopifnot(!anyDuplicated(ph$ids), is.null(ids) || identical(ids, ph$ids),
            all(is.finite(ph$y)), length(ph$y) == length(ph$ids))
  X <- g$X[ph$ids, , drop = FALSE]
  sx <- colSums(X)
  keep <- sx >= s$min_n_rec & colSums(X * X) - sx * sx / nrow(X) > 0
  if (!any(keep)) return(list(status = "no_snps_after_tissue_qc"))
  list(status = "ok", X = X[, keep, drop = FALSE], y = as.numeric(ph$y),
       mean_read = ph$mean_read, median_read = ph$median_read)
}

sub_score <- function(row, d, fit, method) {
  # One row per tag. The joint outcome is repeated for ease of grouping.
  # Do not count a broad CS containing both sites as two signals.
  row$model <- method
  row$n_hp <- NA_integer_
  row$forced <- row$any_cs <- row$high <- row$low_only <- row$lead_high <- NA
  row$primary_and_shared <- row$primary_and_tag <- NA
  row$pip <- row$tag_delta_high <- row$tag_lfsr_high <- NA_real_
  if (d$status != "ok") return(row)

  slider <- method == "npmle"
  ids <- colnames(d$X)
  stopifnot(identical(colnames(fit$alpha), ids))
  k <- match(row$snp, ids)
  row$pip <- sem_pip(fit)[k]
  tab <- sem_cs(fit)
  hp <- which(tab$purity > .5)
  row$n_hp <- length(hp)
  high <- fit$sets$cs[hp]
  row$high <- k %in% unlist(high, use.names = FALSE)
  row$lead_high <- k %in% tab$lead_index[hp]
  if (slider) {
    sem_validate_slider(fit)
    row$forced <- fit$delta_forced[k]
    # Slider suppresses failures of its native purity screen. Recover tag
    # membership in active 95% sets before that screen without a second fit.
    # Membership only, so duplicate sets do not affect the result.
    stopifnot(!isTRUE(fit$null_index > 0), length(fit$V) == nrow(fit$alpha))
    raw <- lapply(which(fit$V > 1e-9), function(l) {
      a <- fit$alpha[l, ]
      j <- order(a, decreasing = TRUE)
      j[seq_len(match(TRUE, cumsum(a[j]) >= .95, nomatch = length(j)))]
    })
    # Conditional SNP posterior in the highest-alpha high-purity component
    # containing the tag. This is not a CS-level lfsr.
    for (i in which(row$high)) {
      ix <- hp[vapply(high, function(x) k[i] %in% x, logical(1))]
      components <- tab$component[ix]
      l <- components[which.max(fit$alpha[components, k[i]])]
      tag <- sem_delta(fit$alpha_delta[l, k[i], ], fit$delta_grid)
      row$tag_delta_high[i] <- tag$delta_mean
      row$tag_lfsr_high[i] <- tag$lfsr
    }
  } else {
    # The matched SuSiE workhorse returns sets with min_abs_corr = 0.
    raw <- fit$sets$cs
  }
  row$any_cs <- k %in% unlist(raw, use.names = FALSE)
  stopifnot(all(!row$high | row$any_cs), all(!row$any_cs | row$tag_retained))
  row$low_only <- row$any_cs & !row$high
  primary <- k[row$tag == "primary"]
  a <- vapply(high, function(x) primary %in% x, logical(1))
  distinct <- function(target) {
    b <- vapply(high, function(x) any(target %in% x), logical(1))
    any(a & !b) && any(!a & b)
  }
  row$primary_and_tag <- vapply(k, distinct, logical(1))
  row$primary_and_tag[row$tag == "primary"] <- NA
  row$primary_and_shared <- distinct(k[row$tag %in% c("secondary", "partner")])
  row
}

sub_summary <- function(draws) {
  # All paired fits form the denominator, even when a tag failed SNP QC.
  groups <- split(draws, list(draws$n, draws$tag), drop = TRUE)
  ans <- lapply(groups, function(x) {
    a <- x[x$model == "additive", ]
    b <- x[x$model == "npmle", ]
    ok <- a$status == "ok"
    stopifnot(identical(a$replicate, b$replicate), !anyDuplicated(a$replicate),
              identical(a$status, b$status), identical(a$tag_retained, b$tag_retained))
    A <- a$primary_and_shared[ok]
    B <- b$primary_and_shared[ok]
    data.frame(n = a$n[1], tag = a$tag[1], snp = a$snp[1], planned = nrow(a),
      failed_qc = sum(!ok), paired = sum(ok), retained = sum(a$tag_retained[ok]),
      forced = sum(b$forced, na.rm = TRUE),
      additive_low_only = sum(a$low_only[ok]), npmle_low_only = sum(b$low_only[ok]),
      additive_high = sum(a$high[ok]), npmle_high = sum(b$high[ok]),
      additive_lead = sum(a$lead_high[ok]), npmle_lead = sum(b$lead_high[ok]),
      shared_pair_both = sum(A & B), shared_pair_neither = sum(!A & !B),
      shared_pair_additive_only = sum(A & !B), shared_pair_npmle_only = sum(!A & B))
  })
  out <- do.call(rbind, ans)
  rownames(out) <- NULL
  out
}

sub_run <- function(g, z, shared, reps = 20L, n = 115L) {
  s <- z$settings
  v <- z$tissues[["Thyroid"]]
  stopifnot(g$gene == "CYP4F11", z$gene == g$gene, z$method == "npmle", isTRUE(z$complete),
            is.numeric(n), length(n) > 0L, !anyDuplicated(n), all(is.finite(n)),
            all(n == as.integer(n) & n > 0 & n <= v$n),
            is.numeric(reps), length(reps) == 1L, is.finite(reps), reps > 0,
            reps == as.integer(reps), reps < .Machine$integer.max - 4210000L)
  full <- sub_design(g, s)
  stopifnot(full$status == "ok", all(sub_tags %in% colnames(full$X)))
  original <- check_slider(v, full)
  prior <- shared$impl$spe_prior(shared$m$priors[["npmle"]], "Thyroid")
  stopifnot(isTRUE(all.equal(as.numeric(original$delta_prior), as.numeric(prior),
                             tolerance = 1e-10)))
  pool <- rownames(full$X)
  rm(full, original)
  records <- vector("list", 2L * reps * length(n))
  i <- 0L
  for (r in seq_len(reps)) {
    seed <- 4210000L + r
    set.seed(seed, kind = "Mersenne-Twister", sample.kind = "Rejection")
    perm <- sample.int(length(pool))
    for (size in as.integer(n)) {
      message("CYP4F11 Thyroid draw ", r, "/", reps, " n=", size)
      # Prefixes of a single permutation give nested samples at 115 and 141.
      ids <- pool[sort(perm[seq_len(size)])]
      d <- sub_design(g, s, ids)
      G <- g$X[ids, sub_tags, drop = FALSE]
      row <- data.frame(gene = g$gene, tissue = "Thyroid", n_full = length(pool),
        n = size, replicate = r, seed = seed, status = d$status,
        n_snps = if (d$status == "ok") ncol(d$X) else NA_integer_,
        tag = names(sub_tags), snp = unname(sub_tags),
        tag_retained = if (d$status == "ok") sub_tags %in% colnames(d$X) else NA,
        n0 = colSums(G == 0), n1 = colSums(G == 1), n2 = colSums(G == 2),
        row.names = NULL)
      for (method in c("additive", "npmle")) {
        fit <- NULL
        if (d$status == "ok") {
          set.seed(s$seed)
          fit <- if (method == "additive") fit_additive(d) else
            shared$impl$em_fit(d$X, d$y, prior, s, warm = NULL)
        }
        i <- i + 1L
        records[[i]] <- sub_score(row, d, fit, method)
        rm(fit)
      }
    }
  }
  draws <- do.call(rbind, records)
  rownames(draws) <- NULL
  stopifnot(nrow(draws) == length(sub_tags) * length(records))
  list(subsample_draws = draws, subsample_summary = sub_summary(draws))
}
