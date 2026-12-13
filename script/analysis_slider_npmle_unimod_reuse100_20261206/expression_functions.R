# Reconstruction shares the existing EM GTEx loader and PLINK/QC code.
# Only the tissue SNP handling and slider regression differ from the old plots.
sem_load_expression_helpers <- function(s) {
  source(file.path(s$project_dir, "script/analysis_slider_npmle_unimod_reuse100_20261206/support/fit_mix_expression_plot_utils.R"), local = .GlobalEnv)
  invisible(TRUE)
}
sem_load_expression_inputs <- function(s) {
  load_fit_mix_expression_inputs(
    subject_pheno_file = file.path(s$datadir, "GTEx_Analysis_v8_Annotations_SubjectPhenotypesDS.txt.gz"),
    sample_attr_file = file.path(s$datadir, "GTEx_Analysis_v8_Annotations_SampleAttributesDS.txt.gz"),
    expr_file = file.path(s$datadir, "GTEx_Analysis_2017-06-05_v8_RNASeQCv1.1.9_gene_reads.gct.gz"),
    gtf_file = file.path(s$datadir, "Homo_sapiens.GRCh38.103.chr.reformatted.collapse_only.gene.gtf.gz"),
    gene_annotation_function = file.path(s$project_dir, "script/analysis_slider_npmle_unimod_reuse100_20261206/support/get_gene_annotations.R"))
}
sem_prepare_gene <- function(gene, shared, s, recovery_identity = NULL) {
  # Frozen recovery metadata disambiguates renamed genes by stable Ensembl ID.
  if (!is.null(recovery_identity$stable_id)) {
    stable <- sub("\\..*$", "", recovery_identity$stable_id)
    j <- which(sub("\\..*$", "", shared$gene_info$Name) == stable)
    if (length(j) != 1L) stop("Recovery gene ID is ambiguous in expression input.")
    shared$gene_info$Description[shared$gene_info$Description == gene] <- ""
    shared$gene_info$Description[j] <- gene
    if (!"ensembl" %in% names(shared$gene_annotations)) stop("No ensembl column for recovery annotation.")
    jj <- which(sub("\\..*$", "", shared$gene_annotations$ensembl) == stable)
    if (length(jj) != 1L) stop("Recovery gene ID is ambiguous in annotation.")
    shared$gene_annotations$gene_name[shared$gene_annotations$gene_name == gene] <- ""
    shared$gene_annotations$gene_name[jj] <- gene
  }
  temp_dir <- file.path(s$output_dir, "temp_plink")
  dir.create(temp_dir, recursive = TRUE, showWarnings = FALSE)
  prepare_fit_mix_gene_data(gene_name = gene, shared_inputs = shared,
    results_dir = s$baseline_dir, temp_dir = temp_dir, plink_exec = file.path(s$datadir, "plink2"),
    geno_file = file.path(s$datadir, "GTEx_Analysis_2017-06-05_v8_WholeGenomeSeq_866Indiv"),
    cis_window = s$cis_window, min_maf_plink = s$min_maf_plink, min_maf = s$min_maf, hwe_thresh = s$hwe_thresh)
}
sem_prepare_tissue <- function(gene_data, tissue, meta, s) {
  pheno <- gene_data$pheno_gene[as.character(gene_data$pheno_gene$SMTS) == tissue, , drop = FALSE]
  ids <- intersect(as.character(pheno$SUBJID), rownames(gene_data$geno_all))
  pheno <- pheno[match(ids, pheno$SUBJID), , drop = FALSE]
  keep <- is.finite(pheno$count) & is.finite(pheno$total_read_count) & pheno$total_read_count > 0 & !is.na(pheno$SEX)
  pheno <- pheno[keep, , drop = FALSE]; ids <- as.character(pheno$SUBJID)
  if (!length(meta$sample_ids) || !identical(ids, as.character(meta$sample_ids)))
    stop("Reconstructed sample IDs/order differ from the saved slider fit.")
  if (length(meta$n_ind) && nrow(pheno) != meta$n_ind) stop("Reconstructed sample count differs.")
  pheno$normalized_expression <- inverse_normal_transform(log1p(pheno$count / (pheno$total_read_count / mean(pheno$total_read_count))))
  y <- inverse_normal_transform(resid(lm(normalized_expression ~ SEX, data = pheno)))
  if (length(meta$mean_phe) && abs(mean(y) - meta$mean_phe) > 1e-8) stop("Reconstructed phenotype mean differs.")
  X <- gene_data$geno_all[ids, , drop = FALSE]
  keep <- colSums(X) >= s$min_n_rec & matrixStats::colSds(X) > 0
  X <- X[, keep, drop = FALSE]
  if (!identical(colnames(X), meta$snps)) stop("Reconstructed slider SNP names/order differ; check frozen QC settings.")
  counts <- cbind(`0` = colSums(X == 0), `1` = colSums(X == 1), `2` = colSums(X == 2))
  if (!isTRUE(all.equal(unname(counts), unname(meta$genotype_counts[, as.character(0:2), drop = FALSE]), check.attributes = FALSE)))
    stop("Genotype counts/allele orientation differ from the saved slider fit.")
  list(X = X, y = y, ids = ids, all_genotypes = gene_data$geno_all[ids, , drop = FALSE])
}
sem_read_priors <- function(s) {
  if (!file.exists(s$prior_file)) stop("Latest prior table missing: ", s$prior_file, ". Set prior_file in settings.R.")
  p <- read.csv(s$prior_file, stringsAsFactors = FALSE, check.names = FALSE)
  cols <- grep("^w_[0-9]+$", names(p), value = TRUE)
  cols <- cols[order(as.integer(sub("w_", "", cols)))]
  if (!length(cols) || !"tissue" %in% names(p) || anyNA(p$tissue) || anyDuplicated(p$tissue)) stop("Invalid prior table.")
  w <- as.matrix(p[cols])
  if (!is.numeric(w) || any(!is.finite(w)) || any(w < 0) || any(abs(rowSums(w) - 1) > 1e-8)) stop("Invalid prior weights.")
  list(table = p, columns = cols, provenance = list(source = normalizePath(s$prior_file, winslash = "/"),
    md5 = unname(tools::md5sum(s$prior_file)), modified = as.character(file.info(s$prior_file)$mtime),
    captured_at = format(Sys.time(), tz = "UTC", usetz = TRUE)))
}
sem_slider_regression <- function(X, y, prior, grid, min_obs, s) {
  if (ncol(X) != 2L || anyDuplicated(colnames(X))) stop("Two distinct CS lead SNPs are required.")
  if (abs(cor(X[, 1], X[, 2])) > 1 - 1e-12) stop("Lead genotypes are perfectly correlated; conditional effects cannot be separated.")
  if (length(grid) != length(prior)) stop("Prior weights/grid length mismatch.")
  if (nzchar(s$slider_library)) .libPaths(c(s$slider_library, .libPaths()))
  if (!requireNamespace("susieRSlidePrior", quietly = TRUE)) stop("Install/load the RCC susieRSlidePrior library, or set slider_library.")
  if (length(min_obs) != 1L || !is.finite(min_obs)) stop("Missing saved min_obs.")
  fit <- susieRSlidePrior::susie(X = X, y = y, L = 2L, delta_grid = grid, delta_prior = prior,
    min_obs = min_obs, standardize = FALSE, estimate_prior_method = "EM",
    min_abs_corr = 0, max_iter = s$regression_max_iter, tol = s$regression_tol, verbose = FALSE)
  fit$call <- NULL
  if (!isTRUE(fit$converged)) stop("Two-lead slider regression did not converge.")
  # coef() retains E(beta * delta), not the generally incorrect E(beta)E(delta).
  cf <- stats::coef(fit)
  if (!is.matrix(cf) || !all(c("additive", "heterozygote") %in% colnames(cf)) ||
      !all(colnames(X) %in% rownames(cf))) stop("Slider package lacks additive/heterozygote coefficient extraction.")
  b <- cf[colnames(X), "additive"]; h <- cf[colnames(X), "heterozygote"]
  contribution <- sweep(X, 2, b, `*`) + sweep(1 * (X == 1), 2, h, `*`)
  # Keep the original response location. Remove only the other SNP contribution.
  adjusted <- cbind(y - contribution[, 2], y - contribution[, 1])
  colnames(adjusted) <- colnames(X)
  list(adjusted = adjusted, fit = fit, coefficients = cf, contribution = contribution)
}

sem_plot_cases <- function(s) {
  if (!requireNamespace("ggplot2", quietly = TRUE) || !requireNamespace("gridExtra", quietly = TRUE))
    stop("Install ggplot2 and gridExtra for the case plots.")
  source(file.path(s$project_dir, "script/analysis_slider_npmle_unimod_reuse100_20261206/model_comparison_functions.R"), local = TRUE)
  source(file.path(s$project_dir, "script/analysis_slider_npmle_unimod_reuse100_20261206/case_pip_functions.R"), local = TRUE)
  plot_data_dir <- sem_prepare_plot_storage(s)
  result <- sem_load_summary(s, "comparison_summary", required = FALSE)
  if (is.null(result)) { message("No comparison cases saved yet; rerun 05 after some genes finish in 03."); return(invisible(data.frame())) }
  # Plot-only threshold: preserve the summary identity while using the requested
  # lfsr < 0.1 for dot colours, including with previously saved 0.05 summaries.
  plot_threshold <- if (is.null(s$case_lfsr_threshold)) 0.10 else s$case_lfsr_threshold
  if (length(plot_threshold) != 1L || !is.finite(plot_threshold) || plot_threshold < 0 || plot_threshold > 1)
    stop("case_lfsr_threshold must be between 0 and 1.")
  cases <- result$cases; progress <- sem_progress_label(result)
  message("Case plots: ", progress)
  folders <- c("one_cs_delta", "additive_1_cs_vs_slider_2_cs")
  for (folder in folders) dir.create(file.path(s$plot_dir, folder), recursive = TRUE, showWarnings = FALSE)
  if (!nrow(cases)) { message("No selected cases; see comparison_errors.csv."); return(invisible(data.frame())) }
  if (s$exclude_forced) {
    forced <- cases$slider1_lead_delta_forced
    if ("slider2_lead_delta_forced" %in% names(cases)) forced <- forced | (!is.na(cases$slider2_lead_delta_forced) & cases$slider2_lead_delta_forced)
    cases <- cases[!forced, , drop = FALSE]
  }
  if (!is.null(s$association_threshold)) cases <- cases[which(cases$min_pv < s$association_threshold), , drop = FALSE]
  cases <- cases[order(cases$gene, cases$tissue), , drop = FALSE]
  if (is.finite(s$max_cases)) cases <- head(cases, s$max_cases)
  cases <- sem_case_plot_distances(cases)
  for (folder in folders) sem_write(cases[cases$case_type == folder, , drop = FALSE], file.path(s$plot_dir, folder, "selected_cases.csv"))
  plot_settings <- s; plot_settings$lfsr_threshold <- plot_threshold
  sem_distance_plots(cases, plot_settings, progress)
  if (!nrow(cases)) return(invisible(data.frame()))
  priors <- shared <- NULL
  if (s$expression_plots) {
    sem_load_expression_helpers(s)
    if (any(cases$case_type == "additive_1_cs_vs_slider_2_cs")) {
      priors <- sem_read_priors(s) # Freeze exactly once before any refits.
      sem_write(priors$table, file.path(s$plot_dir, "additive_1_cs_vs_slider_2_cs", "regression_priors.csv"))
      sem_save(priors$provenance, file.path(plot_data_dir, "additive_1_cs_vs_slider_2_cs", "regression_prior_provenance.rds"))
    }
    shared <- sem_load_expression_inputs(s)
  }
  audits <- list(); cached_gene <- NULL; gene_data <- NULL
  metric_gene <- NULL; model_comparison <- NULL
  for (i in seq_len(nrow(cases))) {
    row <- cases[i, , drop = FALSE]; gene <- row$gene; tissue <- row$tissue
    message(i, "/", nrow(cases), " plots: ", gene, " / ", tissue)
    audit <- tryCatch({
      cache <- readRDS(file.path(s$output_dir, "case_data", row$cache_file))
      if (!identical(cache$case$gene, gene) || !identical(cache$case$tissue, tissue)) stop("Case-cache identity mismatch.")
      if (!identical(metric_gene, gene)) {
        model_comparison <- tryCatch(sem_get_case_plot_models(s, gene), error = identity)
        metric_gene <- gene
      }
      metric <- sem_case_model_metric(cache, model_comparison, tissue)
      pip_data <- sem_case_pruned_pips(cache, model_comparison, tissue)
      xlim <- range(pip_data$position / 1e6, finite = TRUE)
      # Each model gets its own y maximum; no subtraction or rescaling.
      pip_plots <- lapply(c("SuSiE 1.0", "SuSiE slider"),
        function(model) sem_plot_pip(pip_data, model, plot_threshold, xlim,
          n_cs = if (model == "SuSiE 1.0") row$n_cs_additive else row$n_cs_slider))
      top <- sem_align_pip_panels(pip_plots)
      closest <- sem_closest_lead(cache$additive_lead, cache$slider_leads)
      panels <- top; reg <- NULL
      if (s$expression_plots) {
        if (!identical(cached_gene, gene)) {
          gene_data <- tryCatch(sem_prepare_gene(gene, shared, s, cache$recovery_identity), error = identity)
          cached_gene <- gene
        }
        if (inherits(gene_data, "error")) stop(conditionMessage(gene_data))
        d <- sem_prepare_tissue(gene_data, tissue, cache$slider_meta, s)
        leads <- cache$slider_leads$lead_snp
        if (row$case_type == "one_cs_delta") {
          ids <- c(cache$additive_lead, leads)
          if (!all(ids %in% colnames(d$all_genotypes))) stop("Expression lead SNP absent after reconstruction.")
          panels <- c(top, lapply(seq_along(ids), function(j) sem_expression_plot(
            d$all_genotypes[, ids[j]], d$y, paste(c("Additive", "Slider")[j], "CS lead"), ids[j], ylim = range(d$y))))
        } else {
          t <- match(tissue, priors$table$tissue)
          if (is.na(t)) stop("Tissue is missing from the latest prior table.")
          prior <- as.numeric(priors$table[t, priors$columns])
          # The learned CSV schema uses the fixed 17-point grid in saved order.
          if (!isTRUE(all.equal(as.numeric(cache$slider_meta$delta_grid), seq(-1, 1, length.out = length(prior)))))
            stop("Saved delta grid differs from the learned-prior CSV grid.")
          reg <- sem_slider_regression(d$X[, leads, drop = FALSE], d$y, prior,
            cache$slider_meta$delta_grid, cache$slider_meta$min_obs, s)
          panels <- c(top, lapply(seq_along(leads), function(j) sem_expression_plot(d$X[, leads[j]], reg$adjusted[, j],
            paste0(cache$slider_leads$cs[j], " lead: ", leads[j], "\nAdjusted for ", cache$slider_leads$cs[3 - j], " lead"),
            leads[j], TRUE, ylim = range(reg$adjusted))))
        }
      }
      caption <- paste0("Rings: highest-alpha containing CS. Slider dot colour: delta lfsr < ",
                        format(plot_threshold), "; black otherwise. SuSiE 1.0 dots: black.")
      caption <- paste0(caption, "\nCS-pruned PIPs: components with reported CSs only. Independent y scales; no baseline subtraction.")
      if (!is.null(reg)) caption <- paste0(caption, "\nBottom: joint two-lead slider refit with latest frozen tissue prior; 0/1/2 genotypes.")
      if (s$expression_plots) caption <- paste0(caption, " Orange diamonds: genotype group means.")
      caption <- paste(caption, paste(s$iteration, progress, sep = " | "), sep = "\n")
      figure <- gridExtra::arrangeGrob(grobs = panels, ncol = 2,
        top = sem_case_header(gene, tissue, cache, metric),
        bottom = grid::textGrob(caption, gp = grid::gpar(fontsize = 9)))
      filename <- paste0(tools::file_path_sans_ext(row$cache_file), ".png")
      path <- file.path(s$plot_dir, row$case_type, filename)
      ggplot2::ggsave(path, figure, width = 13, height = if (s$expression_plots) 11 else 6.5, dpi = 170, bg = "white")
      if (!is.null(reg)) {
        sem_save(list(coefficients = reg$coefficients, prior = prior, prior_provenance = priors$provenance,
          package_version = as.character(utils::packageVersion("susieRSlidePrior")),
          converged = reg$fit$converged, leads = leads, settings = s,
          formula = "y - other SNP's [g E(beta) + I(g=1) E(beta*delta)]"),
          file.path(plot_data_dir, row$case_type, paste0(tools::file_path_sans_ext(row$cache_file), "_regression.rds")))
      }
      data.frame(gene = gene, tissue = tissue, case_type = row$case_type,
        status = if (s$expression_plots) "plotted" else "pip_only", file = filename, message = "",
        pip_method = "CS-pruned PIPs", pip_prior_tol = 1e-9,
        closest_lead_distance_bp = closest$distance_bp, closest_slider_cs = closest$slider_cs,
        closest_slider_lead_snp = closest$slider_snp,
        likelihood_difference = metric$value, likelihood_status = metric$status, likelihood_sample_check = metric$sample_check,
        prior_md5 = if (is.null(reg)) NA_character_ else priors$provenance$md5)
    }, error = function(e) data.frame(gene = gene, tissue = tissue, case_type = row$case_type,
                                      status = "error", file = NA_character_, message = conditionMessage(e)))
    audits[[i]] <- audit
    # Persist after every case so a long cluster run keeps its progress audit.
    done <- sem_bind(audits)
    for (folder in folders) sem_write(done[done$case_type == folder, , drop = FALSE], file.path(s$plot_dir, folder, "plot_audit.csv"))
  }
  done <- sem_bind(audits)
  sem_warn(done[done$status == "error", , drop = FALSE], "case plots")
  invisible(done)
}
