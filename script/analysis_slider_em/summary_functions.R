sem_summarize_delta <- function(s) {
  files <- sem_files(s); metadata <- sem_metadata(s, files); rows <- audits <- errors <- file_audits <- list()
  included <- character()
  for (i in seq_along(files)) {
    gene <- tools::file_path_sans_ext(basename(files[i]))
    message(i, "/", length(files), ": ", gene)
    out <- tryCatch(sem_read_gene(files[i], s), error = identity)
    if (inherits(out, "error")) {
      incomplete <- inherits(out, "sem_incomplete_checkpoint")
      file_audits[[i]] <- data.frame(file = basename(files[i]), gene = gene,
        status = if (incomplete) "incomplete_checkpoint" else "error", message = conditionMessage(out))
      if (!incomplete) errors[[length(errors) + 1L]] <- sem_error(gene, e = out)
      next
    }
    gene <- attr(out, "gene", exact = TRUE)
    included <- c(included, basename(files[i]))
    file_audits[[i]] <- data.frame(file = basename(files[i]), gene = gene, status = "included", message = "")
    for (tissue in names(out)) {
      x <- out[[tissue]]
      if (is.list(x) && is.null(x$fit_slide_prior) && length(x$status) == 1L &&
          !x$status %in% c("ok", "iteration_cap", "not_converged")) {
        audits[[length(audits) + 1L]] <- data.frame(gene = gene, tissue = tissue, file = basename(files[i]),
          status = "tissue_skipped", fit_status = x$status, n_cs = 0L,
          n_snps = if (length(x$n_snps)) x$n_snps else NA_integer_, converged = NA)
        next
      }
      ans <- tryCatch({
        if (!is.list(x) || is.null(x$fit_slide_prior)) stop("Missing fit_slide_prior.")
        r <- sem_cs_rows(x$fit_slide_prior, x$predictor_map, gene, tissue, s)
        if (nrow(r)) {
          r$file <- basename(files[i]); r$min_pv <- if (length(x$min_pv)) x$min_pv else NA_real_
          r$fit_status <- if (length(x$status)) x$status else if (isTRUE(x$fit_slide_prior$converged)) "ok" else "not_converged"
          r$prior_md5 <- if (length(attr(out, "prior_md5"))) attr(out, "prior_md5") else NA_character_
          r$cs_lfsr_below_threshold <- r$cs_lfsr < s$lfsr_threshold
          r$lead_lfsr_below_threshold <- r$lead_lfsr < s$lfsr_threshold
        }
        list(rows = r, audit = data.frame(gene = gene, tissue = tissue, status = "ok",
          file = basename(files[i]), fit_status = if (length(x$status)) x$status else "legacy",
          source_format = attr(out, "source_format"),
          prior_md5 = if (length(attr(out, "prior_md5"))) attr(out, "prior_md5") else NA_character_,
          n_cs = nrow(r), n_snps = ncol(x$fit_slide_prior$alpha), converged = isTRUE(x$fit_slide_prior$converged),
          online_stage = if (length(attr(out, "online_stage"))) attr(out, "online_stage") else NA_integer_,
          online_batch = if (length(attr(out, "online_batch"))) attr(out, "online_batch") else NA_integer_))
      }, error = identity)
      if (inherits(ans, "error")) {
        errors[[length(errors) + 1L]] <- sem_error(gene, tissue, ans)
        audits[[length(audits) + 1L]] <- data.frame(gene = gene, tissue = tissue, status = "error")
      } else {
        rows[[length(rows) + 1L]] <- ans$rows; audits[[length(audits) + 1L]] <- ans$audit
      }
    }
    te <- attr(out, "tissue_errors", exact = TRUE)
    if (length(te)) for (tissue in names(te)) errors[[length(errors) + 1L]] <-
      data.frame(gene = gene, tissue = tissue, message = paste("Saved tissue error:", paste(unlist(te[[tissue]]), collapse = "; ")))
  }
  metadata$discovered_files <- metadata$files
  metadata$files <- metadata$files[metadata$files$file %in% included, , drop = FALSE]
  rownames(metadata$files) <- NULL
  sem_assert_snapshot(metadata, s)
  result <- list(results = sem_bind(rows), audit = sem_bind(audits), files = sem_bind(file_audits),
                 errors = sem_bind(errors), metadata = metadata)
  result$metadata$lfsr_definition <- "min(P(delta <= 0), P(delta >= 0)); zero mass counts against either nonzero sign"
  result$metadata$forced_filter <- "none"
  sem_save(result, file.path(s$output_dir, "delta_summary.rds"))
  sem_write(result$results, file.path(s$output_dir, "delta_summary.csv"))
  sem_write(result$audit, file.path(s$output_dir, "delta_fit_audit.csv"))
  sem_write(result$files, file.path(s$output_dir, "delta_file_audit.csv"))
  sem_write(result$errors, file.path(s$output_dir, "delta_errors.csv"))
  if (!length(included)) stop("No readable complete gene results. Inspect delta_file_audit.csv and delta_errors.csv.")
  sem_warn(result$errors, "delta_summary"); invisible(result)
}

sem_cross_tissue <- function(s) {
  summary <- sem_load_summary(s, "delta_summary")
  sem_assert_snapshot(summary$metadata, s)
  if (!identical(summary$metadata$settings$high_purity, s$high_purity))
    stop("high_purity changed: regenerate 01 before 02.")
  cs <- summary$results
  seeds <- if (nrow(cs)) cs[which(cs$high_purity), c("gene", "tissue", "cs", "component", "lead_snp", "lead_alpha",
       "lead_pip", "lead_delta_mean", "lead_lfsr", "lead_delta_forced", "purity"), drop = FALSE] else data.frame()
  # Preserve the many source CSs separately; do not duplicate gene/SNP/tissue observations.
  targets <- if (nrow(seeds)) unique(seeds[c("gene", "lead_snp")]) else data.frame()
  tissues <- s$tissues
  if (is.null(tissues)) {
    tissues <- summary$audit$tissue
    if (file.exists(s$prior_file)) tissues <- c(tissues, read.csv(s$prior_file, stringsAsFactors = FALSE)$tissue)
    tissues <- sort(unique(tissues[!is.na(tissues)]))
  }
  rows <- errors <- list()
  for (gene in unique(targets$gene)) {
    message("Cross-tissue: ", gene)
    out <- tryCatch(sem_read_gene(sem_gene_path(s, gene), s), error = identity)
    snps <- targets$lead_snp[targets$gene == gene]
    for (tissue in tissues) {
      blank <- data.frame(gene = gene, snp = snps, tissue = tissue, status = "tissue_missing",
        fit_status = NA_character_,
        passed_qc = NA, in_reported_cs = NA, delta_forced = NA,
        cs = NA_character_, component = NA_integer_, purity = NA_real_,
        alpha = NA_real_, pip = NA_real_, delta_mean = NA_real_, lfsr = NA_real_,
        delta_mean_raw = NA_real_, lfsr_raw = NA_real_, n0 = NA_integer_, n1 = NA_integer_, n2 = NA_integer_)
      ans <- tryCatch({
        if (inherits(out, "error")) stop(conditionMessage(out))
        if (is.null(out[[tissue]])) {
          if (tissue %in% names(attr(out, "tissue_errors", exact = TRUE))) blank$status <- "fit_error"
          blank
        } else if (is.null(out[[tissue]]$fit_slide_prior) && length(out[[tissue]]$status) == 1L &&
                   !out[[tissue]]$status %in% c("ok", "iteration_cap", "not_converged")) {
          blank$status <- "tissue_skipped"; blank$fit_status <- out[[tissue]]$status
          blank
        } else {
          x <- out[[tissue]]; fit <- x$fit_slide_prior
          blank$fit_status <- if (length(x$status)) x$status else if (isTRUE(fit$converged)) "ok" else "not_converged"
          ids <- sem_validate_slider(fit, x$predictor_map); cstab <- sem_cs(fit); pip <- sem_pip(fit)
          j <- match(snps, ids); k <- sem_selected_cs(fit, j)
          blank$status <- "snp_absent_after_qc"; blank$passed_qc <- !is.na(j)
          for (z in which(!is.na(j))) {
            jj <- j[z]; kk <- k[z]
            blank$pip[z] <- pip[jj]; blank$delta_forced[z] <- fit$delta_forced[jj]
            blank[z, c("n0", "n1", "n2")] <- as.list(as.numeric(fit$genotype_counts[jj, as.character(0:2)]))
            blank$in_reported_cs[z] <- !is.na(kk)
            blank$status[z] <- "not_in_reported_cs"
            if (!is.na(kk)) {
              ell <- cstab$component[kk]; d <- sem_delta(fit$alpha_delta[ell, jj, ], fit$delta_grid)
              blank$cs[z] <- cstab$cs[kk]; blank$component[z] <- ell; blank$purity[z] <- cstab$purity[kk]
              blank$alpha[z] <- fit$alpha[ell, jj]; blank$delta_mean_raw[z] <- d$delta_mean; blank$lfsr_raw[z] <- d$lfsr
              if (fit$delta_forced[jj]) blank$status[z] <- "forced_delta_zero"
              else {
                blank$status[z] <- "ok"; blank$delta_mean[z] <- d$delta_mean; blank$lfsr[z] <- d$lfsr
              }
            } else if (fit$delta_forced[jj]) blank$status[z] <- "forced_delta_zero_no_cs"
          }
          blank
        }
      }, error = identity)
      if (inherits(ans, "error")) {
        errors[[length(errors) + 1L]] <- sem_error(gene, tissue, ans)
        blank$status <- "fit_error"; ans <- blank
      }
      rows[[length(rows) + 1L]] <- ans
    }
  }
  sem_assert_snapshot(summary$metadata, s)
  result <- list(results = sem_bind(rows), seeds = seeds, errors = sem_bind(errors),
                 metadata = list(settings = s, generated_at = format(Sys.time(), tz = "UTC", usetz = TRUE),
                   source_summary = summary$metadata, tissues = tissues,
                   rule = "Highest alpha among reported CSs containing this SNP; forced and no-CS values are NA"))
  sem_save(result, file.path(s$output_dir, "cross_tissue_summary.rds"))
  sem_write(result$results, file.path(s$output_dir, "cross_tissue_summary.csv"))
  sem_write(result$seeds, file.path(s$output_dir, "cross_tissue_seed_cs.csv"))
  sem_write(result$errors, file.path(s$output_dir, "cross_tissue_errors.csv"))
  sem_warn(result$errors, "cross_tissue_summary"); invisible(result)
}

sem_pip_rows <- function(slider, additive) {
  sf <- slider$fit_slide_prior; af <- additive$susie_add
  si <- sem_validate_slider(sf, slider$predictor_map); ai <- sem_snps(af, additive$add_predictor_map)
  scs <- sem_cs(sf); acs <- sem_cs(af); sk <- sem_selected_cs(sf); ak <- sem_selected_cs(af)
  delta <- lfsr <- rep(NA_real_, length(si))
  for (j in which(!is.na(sk))) {
    d <- sem_delta(sf$alpha_delta[scs$component[sk[j]], j, ], sf$delta_grid)
    delta[j] <- d$delta_mean; lfsr[j] <- d$lfsr
  }
  make <- function(ids, fit, tab, k, model, idx) data.frame(
    model = model, snp = ids, sem_coordinates(ids), pip = sem_pip(fit),
    cs = tab$cs[k], component = tab$component[k],
    alpha = vapply(seq_along(ids), function(j) if (is.na(k[j])) NA_real_ else fit$alpha[tab$component[k[j]], j], numeric(1)),
    delta_mean = delta[idx], lfsr = lfsr[idx], delta_forced = sf$delta_forced[idx],
    stringsAsFactors = FALSE)
  # Delta annotation on BOTH panels is the slider posterior for the same SNP.
  sem_bind(list(make(ai, af, acs, ak, "SuSiE 1.0", match(ai, si)),
                make(si, sf, scs, sk, "SuSiE slider", seq_along(si))))
}
sem_check_comparison <- function(slider, additive) {
  if (is.null(additive$susie_add)) stop("Missing baseline susie_add.")
  if (length(slider$n_ind) && length(additive$n_ind) && slider$n_ind != additive$n_ind)
    stop("Additive and slider sample counts differ.")
  if (!is.null(additive$sample_ids) && !is.null(slider$sample_ids) &&
      !identical(as.character(additive$sample_ids), as.character(slider$sample_ids)))
    stop("Additive and slider sample IDs/order differ.")
  invisible(TRUE)
}
sem_comparisons <- function(s) {
  summary <- sem_load_summary(s, "delta_summary"); cs <- summary$results
  sem_assert_snapshot(summary$metadata, s)
  rows <- errors <- cases <- list()
  for (gene in unique(cs$gene)) {
    message("Additive comparison: ", gene)
    input <- tryCatch(list(slider = sem_read_gene(sem_gene_path(s, gene), s),
                          baseline = readRDS(file.path(s$baseline_dir, paste0(gene, ".rds")))), error = identity)
    for (tissue in unique(cs$tissue[cs$gene == gene])) {
      ans <- tryCatch({
        if (inherits(input, "error")) stop(conditionMessage(input))
        x <- input$slider[[tissue]]; a <- input$baseline[[tissue]]
        sem_check_comparison(x, a)
        ai <- sem_snps(a$susie_add, a$add_predictor_map); ac <- sem_cs(a$susie_add)
        sc <- cs[cs$gene == gene & cs$tissue == tissue, , drop = FALSE]
        if (nrow(sc) != nrow(sem_cs(x$fit_slide_prior))) stop("Slider fits changed since 01; regenerate summaries.")
        nadd <- nrow(ac); ns <- nrow(sc)
        row <- data.frame(gene = gene, tissue = tissue, n_cs_additive = nadd, n_cs_slider = ns,
          min_pv = if (length(x$min_pv)) x$min_pv else if (length(a$min_pv)) a$min_pv else NA_real_,
          min_pv_source = if (length(x$min_pv)) "slider_metadata" else if (length(a$min_pv)) "baseline_metadata" else "unavailable",
          slider_fit_status = if (length(x$status)) x$status else if (isTRUE(x$fit_slide_prior$converged)) "ok" else "not_converged",
          sample_id_check = if (is.null(a$sample_ids)) "baseline_ids_unavailable" else "matched",
          case_type = NA_character_)
        if (nadd == 1L && ns %in% 1:2) {
          lead <- ai[ac$lead_index[1]]
          if (ns == 1L && lead != sc$lead_snp[1]) row$case_type <- "one_cs_delta"
          if (ns == 2L) row$case_type <- "additive_1_cs_vs_slider_2_cs"
          row$additive_lead_snp <- lead; row$additive_lead_pip <- sem_pip(a$susie_add)[ac$lead_index[1]]
          for (k in seq_len(ns)) {
            for (field in c("cs", "component", "lead_snp", "lead_pip", "lead_alpha", "lead_delta_mean", "lead_lfsr", "lead_delta_forced", "purity"))
              row[[paste0("slider", k, "_", field)]] <- sc[[field]][k]
            row[[paste0("distance", k, "_bp")]] <- sem_distance(lead, sc$lead_snp[k])
          }
          if (ns == 2L) row$between_slider_leads_bp <- sem_distance(sc$lead_snp[1], sc$lead_snp[2])
          if (!is.na(row$case_type)) {
            cache <- list(case = row, pip = sem_pip_rows(x, a), slider_leads = sc,
              additive_lead = lead, additive_lead_index = ac$lead_index[1],
              slider_meta = list(snps = sem_snps(x$fit_slide_prior, x$predictor_map), sample_ids = x$sample_ids,
                n_ind = x$n_ind, mean_phe = x$mean_phe, genotype_counts = x$fit_slide_prior$genotype_counts,
                min_obs = x$fit_slide_prior$min_obs, delta_grid = x$fit_slide_prior$delta_grid),
              recovery_identity = attr(input$slider, "recovery_identity", exact = TRUE))
            # One compact cache per gene/tissue, no posterior arrays or phenotypes.
            id <- paste0(gene, "__", gsub("[^A-Za-z0-9_.-]", "_", tissue), ".rds")
            row$cache_file <- id; cache$case <- row
            sem_save(cache, file.path(s$output_dir, "case_data", id))
            cases[[length(cases) + 1L]] <- row
          }
        }
        row
      }, error = identity)
      if (inherits(ans, "error")) errors[[length(errors) + 1L]] <- sem_error(gene, tissue, ans)
      else rows[[length(rows) + 1L]] <- ans
    }
  }
  sem_assert_snapshot(summary$metadata, s)
  result <- list(results = sem_bind(rows), cases = sem_bind(cases), errors = sem_bind(errors),
                 metadata = list(settings = s, source_summary = summary$metadata))
  sem_save(result, file.path(s$output_dir, "comparison_summary.rds"))
  sem_write(result$results, file.path(s$output_dir, "comparison_summary.csv"))
  sem_write(result$cases, file.path(s$output_dir, "selected_cases.csv"))
  sem_write(result$errors, file.path(s$output_dir, "comparison_errors.csv"))
  sem_warn(result$errors, "comparison_summary"); invisible(result)
}
