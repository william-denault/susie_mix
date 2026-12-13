sem_delta_gene <- function(task, s) {
  files <- task$file; rows <- audits <- errors <- file_audits <- list()
  included <- character()
  for (i in seq_along(files)) {
    gene <- tools::file_path_sans_ext(basename(files[i]))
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
  list(results = sem_bind(rows), audit = sem_bind(audits), files = sem_bind(file_audits), errors = sem_bind(errors))
}

sem_summarize_delta <- function(s) {
  saved <- sem_finished_summary(s, "delta")
  if (!is.null(saved)) return(invisible(saved))
  manifest_file <- sem_manifest_path(s, "delta")
  if (isTRUE(s$resume) && !isTRUE(s$refresh_inputs) && file.exists(manifest_file)) {
    prior_plan <- readRDS(manifest_file)
    if (identical(prior_plan$metadata$settings$results_root, s$results_root) &&
        identical(prior_plan$metadata$settings$iteration, s$iteration))
      files <- vapply(prior_plan$tasks, `[[`, character(1), "file")
    else files <- sem_files(s)
  } else files <- sem_files(s)
  tasks <- lapply(files, function(f) {
    gene <- tools::file_path_sans_ext(basename(f))
    if (!is.null(s$gene_index)) {
      j <- match(basename(f), s$gene_index$file)
      if (!is.na(j)) gene <- s$gene_index$gene[j]
    }
    sem_task(f, gene)
  })
  result <- sem_run_stage(s, "delta", tasks, sem_metadata(s, files), sem_delta_gene)
  if (!any(result$files$status == "included")) stop("No readable complete gene results. Inspect delta_file_audit.csv and delta_errors.csv.")
  invisible(result)
}

sem_cross_tissue_gene <- function(task, s) {
  seeds <- task$signature$upstream$seeds
  tissues <- task$signature$upstream$tissues
  targets <- unique(seeds[c("gene", "lead_snp")])
  rows <- errors <- list()
  for (gene in unique(targets$gene)) {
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
  list(results = sem_bind(rows), seeds = seeds, errors = sem_bind(errors))
}

sem_cross_tissue <- function(s) {
  summary <- sem_load_summary(s, "delta_summary")
  sem_assert_snapshot(summary$metadata, s)
  if (!identical(summary$metadata$settings$high_purity, s$high_purity))
    stop("high_purity changed: regenerate 01 before 02.")
  cs <- summary$results
  seeds <- if (nrow(cs)) cs[which(cs$high_purity), c("gene", "tissue", "cs", "component", "lead_snp", "lead_alpha",
       "lead_pip", "lead_delta_mean", "lead_lfsr", "lead_delta_forced", "purity"), drop = FALSE] else data.frame()
  tissues <- s$tissues
  if (is.null(tissues)) {
    tissues <- summary$audit$tissue
    if (file.exists(s$prior_file)) tissues <- c(tissues, read.csv(s$prior_file, stringsAsFactors = FALSE)$tissue)
    tissues <- sort(unique(tissues[!is.na(tissues)]))
  }
  saved <- sem_finished_summary(s, "cross_tissue", summary, tissues)
  if (!is.null(saved)) return(invisible(saved))
  by_gene <- if (nrow(seeds)) split(seeds, seeds$gene) else list()
  tasks <- lapply(names(by_gene), function(gene) sem_task(sem_gene_path(s, gene), gene,
    upstream = list(seeds = sem_frame(by_gene[[gene]]), tissues = tissues)))
  metadata <- list(settings = s, source_summary = summary$metadata, tissues = tissues,
    rule = "Highest alpha among reported CSs containing this SNP; forced and no-CS values are NA")
  sem_run_stage(s, "cross_tissue", tasks, metadata, sem_cross_tissue_gene)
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

sem_reusable_case <- function(s, gene, tissue, sc) {
  id <- paste0(gene, "__", gsub("[^A-Za-z0-9_.-]", "_", tissue), ".rds")
  path <- file.path(s$output_dir, "case_data", id)
  if (!file.exists(path)) return(NULL)
  z <- tryCatch(readRDS(path), error = function(e) NULL)
  if (is.null(z) || !identical(z$case$gene, gene) || !identical(z$case$tissue, tissue) ||
      !isTRUE(all.equal(sem_frame(z$slider_leads), sem_frame(sc), check.attributes = FALSE))) return(NULL)
  inputs <- c(sem_gene_path(s, gene), file.path(s$baseline_dir, paste0(gene, ".rds")))
  if (!is.null(z$input_signature) &&
      !identical(z$input_signature, list(input = sem_stamp(inputs[1]), baseline = sem_stamp(inputs[2])))) return(NULL)
  times <- as.numeric(file.info(inputs)$mtime)
  if (anyNA(times) || any(times > as.numeric(file.info(path)$mtime))) return(NULL)
  z
}
sem_case_matches_baseline <- function(cache, a) {
  snps <- sem_snps(a$susie_add, a$add_predictor_map)
  tab <- cache$pip[cache$pip$model == "SuSiE 1.0", , drop = FALSE]
  identical(as.character(tab$snp), snps) &&
    isTRUE(all.equal(as.numeric(tab$pip), sem_pip(a$susie_add), tolerance = 1e-12))
}
sem_comparison_gene <- function(task, s) {
  gene <- task$gene; cs <- task$signature$upstream
  baseline <- tryCatch(readRDS(file.path(s$baseline_dir, paste0(gene, ".rds"))), error = identity)
  slider <- NULL; rows <- errors <- cases <- list(); reused <- 0L
  for (tissue in unique(cs$tissue)) {
    ans <- tryCatch({
      if (inherits(baseline, "error")) stop(conditionMessage(baseline))
      a <- baseline[[tissue]]
      if (is.null(a$susie_add)) stop("Missing baseline susie_add.")
      ai <- sem_snps(a$susie_add, a$add_predictor_map); ac <- sem_cs(a$susie_add)
      sc <- cs[cs$tissue == tissue, , drop = FALSE]
      nadd <- nrow(ac); ns <- nrow(sc)
      minpv <- if (length(sc$min_pv) && is.finite(sc$min_pv[1])) sc$min_pv[1] else if (length(a$min_pv)) a$min_pv else NA_real_
      row <- data.frame(gene = gene, tissue = tissue, n_cs_additive = nadd, n_cs_slider = ns,
        min_pv = minpv, min_pv_source = if (length(sc$min_pv) && is.finite(sc$min_pv[1])) "slider_metadata" else
          if (length(a$min_pv)) "baseline_metadata" else "unavailable",
        slider_fit_status = if (length(sc$fit_status)) sc$fit_status[1] else "legacy",
        sample_id_check = "not_checked_nonselected", case_type = NA_character_)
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
          cached <- if (isTRUE(s$resume)) sem_reusable_case(s, gene, tissue, sc) else NULL
          if (!is.null(cached) && identical(cached$additive_lead, lead) && sem_case_matches_baseline(cached, a)) {
            sem_check_comparison(cached$slider_meta, a)
            cache <- cached; reused <- reused + 1L
          } else {
            # Most genes/tissues are not selected. Their slider CS counts/leads
            # are already in 01, so avoid rereading their large posterior arrays.
            if (is.null(slider)) slider <- tryCatch(sem_read_gene(task$file, s), error = identity)
            if (inherits(slider, "error")) stop(conditionMessage(slider))
            x <- slider[[tissue]]; sem_check_comparison(x, a)
            if (nrow(sem_cs(x$fit_slide_prior)) != ns) stop("Slider fits changed since 01; regenerate that summary.")
            cache <- list(pip = sem_pip_rows(x, a), slider_leads = sc,
              additive_lead = lead, additive_lead_index = ac$lead_index[1],
              slider_meta = list(snps = sem_snps(x$fit_slide_prior, x$predictor_map), sample_ids = x$sample_ids,
                n_ind = x$n_ind, mean_phe = x$mean_phe, genotype_counts = x$fit_slide_prior$genotype_counts,
                min_obs = x$fit_slide_prior$min_obs, delta_grid = x$fit_slide_prior$delta_grid),
              recovery_identity = attr(slider, "recovery_identity", exact = TRUE))
          }
          row$sample_id_check <- if (is.null(a$sample_ids)) "baseline_ids_unavailable" else "matched"
          id <- paste0(gene, "__", gsub("[^A-Za-z0-9_.-]", "_", tissue), ".rds")
          row$cache_file <- id; cache$case <- row; cache$input_signature <- task$signature[c("input", "baseline")]
          sem_save(cache, file.path(s$output_dir, "case_data", id))
          cases[[length(cases) + 1L]] <- row
        }
      }
      row
    }, error = identity)
    if (inherits(ans, "error")) errors[[length(errors) + 1L]] <- sem_error(gene, tissue, ans)
    else rows[[length(rows) + 1L]] <- ans
  }
  list(results = sem_bind(rows), cases = sem_bind(cases), errors = sem_bind(errors), reused_cases = reused)
}
sem_comparisons <- function(s) {
  summary <- sem_load_summary(s, "delta_summary")
  sem_assert_snapshot(summary$metadata, s)
  saved <- sem_finished_summary(s, "comparison", summary)
  if (!is.null(saved)) return(invisible(saved))
  cs <- summary$results
  by_gene <- if (nrow(cs)) split(cs, cs$gene) else list()
  tasks <- lapply(names(by_gene), function(gene) sem_task(sem_gene_path(s, gene), gene,
    upstream = by_gene[[gene]], baseline = file.path(s$baseline_dir, paste0(gene, ".rds"))))
  metadata <- list(settings = s, source_summary = summary$metadata)
  sem_run_stage(s, "comparison", tasks, metadata, sem_comparison_gene)
}

# Older 03 already wrote individual case RDS files, even before it could save
# comparison_summary.rds. These can be inspected while that old job is running.
sem_partial_case_summary <- function(s) {
  paths <- list.files(file.path(s$output_dir, "case_data"), pattern = "\\.rds$", full.names = TRUE)
  if (!length(paths)) return(NULL)
  delta <- sem_load_summary(s, "delta_summary", required = FALSE)
  if (is.null(delta) || !nrow(delta$results)) return(NULL)
  cs <- delta$results; rows <- list()
  for (path in paths) {
    z <- tryCatch(readRDS(path), error = function(e) NULL)
    if (is.null(z) || NROW(z$case) != 1L) next
    sc <- cs[cs$gene == z$case$gene & cs$tissue == z$case$tissue, , drop = FALSE]
    if (!nrow(sc) || is.null(sem_reusable_case(s, z$case$gene, z$case$tissue, sc))) next
    rows[[length(rows) + 1L]] <- z$case
  }
  cases <- sem_bind(rows)
  if (!nrow(cases)) return(NULL)
  message("Using ", nrow(cases), " validated existing case files from an unfinished comparison summary.")
  list(results = cases, cases = cases, errors = data.frame(), metadata = list(settings = s,
    source_summary = delta$metadata, progress = list(processed = length(unique(cases$gene)),
      total = length(unique(cs$gene)), complete = FALSE, source_complete = sem_is_complete(delta), case_cache_only = TRUE)))
}
