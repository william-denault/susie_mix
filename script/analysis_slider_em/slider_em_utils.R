# Base-R summary helpers: no fitter is needed to read saved posterior arrays.
sem_bind <- function(rows) {
  rows <- Filter(function(x) is.data.frame(x) && nrow(x) > 0L, rows)
  if (!length(rows)) return(data.frame())
  columns <- unique(unlist(lapply(rows, names)))
  rows <- lapply(rows, function(x) {
    for (nm in setdiff(columns, names(x))) x[[nm]] <- NA
    x[columns]
  })
  if (requireNamespace("data.table", quietly = TRUE))
    return(as.data.frame(data.table::rbindlist(rows, use.names = TRUE)))
  ans <- do.call(rbind, rows); rownames(ans) <- NULL; ans
}
sem_path <- function(path, root) {
  if (grepl("^(/|[A-Za-z]:[/\\\\])", path)) path else file.path(root, path)
}
sem_context <- function(settings) {
  s <- settings
  s$project_dir <- normalizePath(s$project_dir, winslash = "/", mustWork = TRUE)
  iteration <- suppressWarnings(as.integer(sub("^iteration_", "", s$iteration)))
  if (length(iteration) != 1L || is.na(iteration) || iteration < 0) stop("Use an explicit iteration number.")
  s$iteration <- sprintf("iteration_%03d", iteration)
  s$results_root <- sem_path(s$results_root, s$project_dir)
  s$baseline_dir <- sem_path(s$baseline_dir, s$project_dir)
  s$results_dir <- file.path(s$results_root, s$iteration, "results")
  s$output_dir <- file.path(sem_path(s$summary_root, s$project_dir), s$iteration)
  s$plot_dir <- file.path(s$output_dir, "plot")
  if (!is.finite(s$high_purity) || s$high_purity < 0 || s$high_purity > 1)
    stop("high_purity must be between 0 and 1.")
  if (is.null(s$prior_file)) {
    s$prior_file <- file.path(s$results_root, "latest_priors.csv")
    legacy <- file.path(s$results_root, "online_latest_priors.csv")
    if (!file.exists(s$prior_file) && file.exists(legacy)) s$prior_file <- legacy
  } else s$prior_file <- sem_path(s$prior_file, s$project_dir)
  s$gene_index <- NULL
  manifest <- file.path(s$results_root, "inputs/genes.csv")
  if (file.exists(manifest)) {
    m <- read.csv(manifest, stringsAsFactors = FALSE)
    if (!all(c("index", "gene") %in% names(m)) || anyNA(m$index) || anyNA(m$gene) ||
        any(m$index < 1 | m$index != as.integer(m$index)) || any(!nzchar(m$gene)) ||
        anyDuplicated(m$index) || anyDuplicated(m$gene)) stop("Invalid inputs/genes.csv gene index.")
    m$file <- sprintf("gene_%06d.rds", m$index)
    s$gene_index <- m
  }
  s
}
sem_gene_path <- function(s, gene) {
  if (is.null(s$gene_index)) return(file.path(s$results_dir, paste0(gene, ".rds")))
  i <- match(gene, s$gene_index$gene)
  if (is.na(i)) stop("Gene absent from indexed input manifest: ", gene)
  file.path(s$results_dir, s$gene_index$file[i])
}
sem_files <- function(s) {
  x <- sort(list.files(s$results_dir, pattern = "\\.rds$", full.names = TRUE, ignore.case = TRUE))
  if (!length(x)) stop("No saved gene fits in ", s$results_dir)
  x
}
sem_write <- function(x, path) {
  sem_atomic_write(path, function(tmp) write.csv(x, tmp, row.names = FALSE, na = "NA"))
}
sem_save <- function(x, path) {
  sem_atomic_write(path, function(tmp) saveRDS(x, tmp))
}
sem_atomic_write <- function(path, writer) {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  tmp <- tempfile(paste0(".", basename(path), ".tmp-"), tmpdir = dirname(path))
  on.exit(if (file.exists(tmp)) unlink(tmp), add = TRUE)
  writer(tmp)
  # Same-filesystem rename publishes a complete file. Never unlink the old
  # destination first: a killed writer must leave the previous version intact.
  if (!file.rename(tmp, path)) stop("Cannot atomically publish ", path)
  invisible(path)
}
sem_error <- function(gene, tissue = NA_character_, e) {
  data.frame(gene = gene, tissue = tissue, message = conditionMessage(e))
}
sem_warn <- function(errors, label) {
  if (nrow(errors)) warning(nrow(errors), " error(s) in ", label, "; inspect its errors CSV.", call. = FALSE)
}
sem_metadata <- function(s, files) {
  fi <- file.info(files)
  list(schema_version = 2L, generated_at = format(Sys.time(), tz = "UTC", usetz = TRUE),
       settings = s, files = data.frame(file = basename(files), bytes = fi$size,
       modified = as.character(fi$mtime)),
       note = "Snapshot of files present, not a claim that the RCC iteration is complete.")
}
sem_assert_snapshot <- function(metadata, s) {
  # New genes may finish while this analysis runs. Follow only the frozen files
  # selected by 01; never mix newly arriving fits into 02 or 03 implicitly.
  current <- sem_metadata(s, file.path(s$results_dir, metadata$files$file))$files
  if (!identical(current, metadata$files))
    stop("Iteration result files changed since the delta summary was generated. Rerun 01, then 02 and 03 on the same snapshot.")
}
sem_read_gene <- function(file, s) {
  out <- readRDS(file)
  if (!is.list(out) || !is.null(out$error)) stop("Gene result is invalid or contains a gene-level error: ", paste(out$error, collapse = "; "))
  if (is.list(out$tissues) && !is.null(out$complete)) {
    cp <- out
    if (!isTRUE(cp$complete)) stop(structure(list(message = "Incomplete gene checkpoint; excluded from this snapshot.", call = NULL),
      class = c("sem_incomplete_checkpoint", "error", "condition")))
    if (length(cp$iteration) != 1L || is.na(cp$iteration) || cp$iteration != as.integer(sub("iteration_", "", s$iteration)))
      stop("Checkpoint iteration does not match requested iteration.")
    if (length(cp$index) != 1L || is.na(cp$index) || length(cp$gene) != 1L || is.na(cp$gene) || !nzchar(cp$gene) ||
        basename(file) != sprintf("gene_%06d.rds", cp$index)) stop("Invalid checkpoint gene/index identity.")
    if (is.null(s$gene_index)) stop("Indexed checkpoints require results_root/inputs/genes.csv.")
    m <- match(cp$index, s$gene_index$index)
    if (is.na(m) || cp$gene != s$gene_index$gene[m]) stop("Checkpoint gene differs from inputs/genes.csv.")
    out <- cp$tissues
    for (tissue in names(out)) {
      x <- out[[tissue]]
      if (!is.list(x) || length(x$status) != 1L || is.na(x$status)) stop("Missing checkpoint tissue status: ", tissue)
      if (x$status %in% c("ok", "iteration_cap")) {
        if (is.null(x$fit_slide_prior) || !length(x$snps) ||
            !identical(as.character(x$snps), colnames(x$fit_slide_prior$alpha)))
          stop("Missing fit or inconsistent checkpoint SNP order: ", tissue)
        x$predictor_map <- data.frame(predictor_index = seq_along(x$snps), predictor_name = x$snps, snp = x$snps)
        x$n_ind <- x$n
      } else if (!is.null(x$fit_slide_prior)) stop("Unexpected fitted checkpoint status: ", x$status)
      out[[tissue]] <- x
    }
    attr(out, "gene") <- cp$gene
    attr(out, "em_iteration") <- cp$iteration
    attr(out, "online_stage") <- cp$stage
    attr(out, "online_batch") <- cp$batch
    attr(out, "prior_md5") <- cp$prior_md5
    attr(out, "fit_policy") <- cp$fit_policy
    attr(out, "source_format") <- "indexed_checkpoint"
    # The cached expression ID disambiguates renamed genes during later plots.
    if ("expression_id" %in% names(s$gene_index) && !is.na(s$gene_index$expression_id[m]) && nzchar(s$gene_index$expression_id[m]))
      attr(out, "recovery_identity") <- list(stable_id = sub("\\..*$", "", s$gene_index$expression_id[m]))
  } else {
    attr(out, "gene") <- tools::file_path_sans_ext(basename(file))
    attr(out, "source_format") <- "legacy_tissue_list"
  }
  if (length(out) && (is.null(names(out)) || anyNA(names(out)) || any(!nzchar(names(out))) || anyDuplicated(names(out))))
    stop("Gene result must have unique tissue names.")
  it <- attr(out, "em_iteration", exact = TRUE)
  if (!is.null(it) && as.integer(it) != as.integer(sub("iteration_", "", s$iteration)))
    stop("Saved iteration tag does not match requested iteration.")
  out
}
sem_snps <- function(fit, map = NULL) {
  if (!is.matrix(fit$alpha) || !ncol(fit$alpha) || any(!is.finite(fit$alpha)) ||
      any(fit$alpha < 0 | fit$alpha > 1 + 1e-8)) stop("Invalid alpha matrix.")
  if (!is.null(fit$null_index) && fit$null_index > 0L) stop("Explicit null SNP is not supported in these GTEx summaries.")
  snps <- colnames(fit$alpha)
  if (!is.null(map)) {
    if (!all(c("predictor_index", "snp") %in% names(map)) ||
        !setequal(map$predictor_index, seq_len(ncol(fit$alpha))) || anyDuplicated(map$predictor_index))
      stop("Invalid predictor map.")
    map <- map[match(seq_len(ncol(fit$alpha)), map$predictor_index), , drop = FALSE]
    if (!is.null(snps) && "predictor_name" %in% names(map) &&
        !identical(snps, as.character(map$predictor_name))) stop("Predictor names/order differ from the saved map.")
    snps <- as.character(map$snp)
  }
  if (length(snps) != ncol(fit$alpha) || anyNA(snps) || any(!nzchar(snps)) || anyDuplicated(snps))
    stop("Missing or duplicated biological SNP IDs.")
  snps
}
sem_validate_slider <- function(fit, map = NULL) {
  snps <- sem_snps(fit, map)
  grid <- fit$delta_grid
  if (!length(grid) || any(!is.finite(grid)) || anyDuplicated(grid) || any(abs(grid) > 1) || !any(grid == 0) ||
      !identical(dim(fit$alpha_delta), c(dim(fit$alpha), length(grid))))
    stop("Missing/incompatible alpha_delta or delta_grid. Keep posterior arrays in RCC fits.")
  if (any(!is.finite(fit$alpha_delta)) || any(fit$alpha_delta < 0)) stop("Invalid alpha_delta.")
  if (!is.logical(fit$delta_forced) || length(fit$delta_forced) != length(snps) || anyNA(fit$delta_forced))
    stop("Missing/incompatible delta_forced flags.")
  if (!is.matrix(fit$genotype_counts) || nrow(fit$genotype_counts) != length(snps) ||
      !all(as.character(0:2) %in% colnames(fit$genotype_counts))) stop("Missing genotype counts.")
  if (any(!is.finite(fit$genotype_counts)) || any(fit$genotype_counts < 0)) stop("Invalid genotype counts.")
  # A component slice avoids a large apply() copy of the whole L x p x K array.
  for (ell in seq_len(nrow(fit$alpha))) {
    w <- matrix(fit$alpha_delta[ell, , ], nrow = length(snps))
    if (any(abs(rowSums(w) - fit$alpha[ell, ]) > 1e-7)) stop("alpha_delta does not sum to alpha.")
    if (any(w[fit$delta_forced, grid != 0, drop = FALSE] > 1e-10)) stop("Forced SNP has nonzero-delta posterior mass.")
  }
  snps
}
sem_delta <- function(weights, grid, prefix = "") {
  if (length(weights) != length(grid) || any(!is.finite(weights)) || any(weights < 0) || sum(weights) <= 0)
    stop("Delta posterior has no finite positive mass.")
  p <- weights / sum(weights)
  neg <- sum(p[grid < 0]); zero <- sum(p[grid == 0]); pos <- sum(p[grid > 0])
  mu <- sum(p * grid)
  ans <- c(delta_mean = mu, delta_sd = sqrt(max(0, sum(p * grid^2) - mu^2)),
           p_recessive_like = neg, p_recessive = sum(p[grid == -1]),
           p_additive = zero, p_dominant_like = pos, p_dominant = sum(p[grid == 1]),
           lfsr = zero + min(neg, pos))
  as.list(setNames(ans, paste0(prefix, names(ans))))
}
sem_cs <- function(fit) {
  cs <- fit$sets$cs
  if (!length(cs)) return(data.frame())
  ell <- fit$sets$cs_index
  if (length(ell) != length(cs) || anyNA(ell) || any(ell != as.integer(ell) | ell < 1 | ell > nrow(fit$alpha)))
    stop("Invalid sets$cs_index.")
  nms <- names(cs)
  if (is.null(nms)) nms <- paste0("L", ell)
  if (anyNA(nms) || any(!nzchar(nms)) || anyDuplicated(nms)) stop("Invalid CS names.")
  purity <- rep(NA_real_, length(cs))
  pu <- fit$sets$purity
  if (!is.null(pu) && "min.abs.corr" %in% colnames(pu)) {
    if (!is.null(rownames(pu)) && all(nms %in% rownames(pu))) purity <- as.numeric(pu[nms, "min.abs.corr"])
    else if (nrow(pu) == length(cs)) purity <- as.numeric(pu[, "min.abs.corr"])
    else stop("CS purity rows do not match credible sets.")
  }
  leads <- vapply(seq_along(cs), function(k) {
    j <- cs[[k]]
    if (!length(j) || anyNA(j) || any(j != as.integer(j) | j < 1 | j > ncol(fit$alpha)) || anyDuplicated(j))
      stop("Invalid CS members.")
    as.integer(j[which.max(fit$alpha[ell[k], j])])
  }, integer(1))
  data.frame(cs_number = seq_along(cs), cs = nms, component = ell,
             n_snps = lengths(cs), purity = purity, lead_index = leads)
}
sem_pip <- function(fit) {
  if (length(fit$pip) != ncol(fit$alpha) || any(!is.finite(fit$pip)) || any(fit$pip < 0 | fit$pip > 1 + 1e-8))
    stop("Missing/invalid saved marginal SNP PIPs.")
  as.numeric(fit$pip)
}
sem_selected_cs <- function(fit, indices = seq_len(ncol(fit$alpha))) {
  cs <- sem_cs(fit)
  selected <- rep(NA_integer_, length(indices)); scores <- rep(-Inf, length(indices))
  # Ties: smallest component index, then saved CS order.
  if (nrow(cs)) for (k in order(cs$component, cs$cs_number)) {
    loc <- which(indices %in% fit$sets$cs[[k]])
    a <- fit$alpha[cs$component[k], indices[loc]]
    use <- loc[a > scores[loc]]
    selected[use] <- k; scores[use] <- fit$alpha[cs$component[k], indices[use]]
  }
  selected
}
sem_cs_rows <- function(fit, map, gene, tissue, s) {
  snps <- sem_validate_slider(fit, map); pip <- sem_pip(fit); tab <- sem_cs(fit)
  sem_bind(lapply(seq_len(nrow(tab)), function(k) {
    j <- fit$sets$cs[[k]]; ell <- tab$component[k]; lead <- tab$lead_index[k]
    a <- fit$alpha[ell, j]; coverage <- sum(a)
    weights <- colSums(matrix(fit$alpha_delta[ell, j, , drop = FALSE], nrow = length(j)))
    data.frame(gene = gene, tissue = tissue, tab[k, ],
      high_purity = is.finite(tab$purity[k]) && tab$purity[k] >= s$high_purity,
      cs_coverage = coverage, lead_snp = snps[lead], lead_alpha = fit$alpha[ell, lead], lead_pip = pip[lead],
      lead_delta_forced = fit$delta_forced[lead], lead_n0 = fit$genotype_counts[lead, "0"],
      lead_n1 = fit$genotype_counts[lead, "1"], lead_n2 = fit$genotype_counts[lead, "2"],
      min_obs = if (length(fit$min_obs)) fit$min_obs else NA_real_,
      cs_forced_mass = sum(a * fit$delta_forced[j]) / coverage,
      converged = isTRUE(fit$converged),
      sem_delta(weights, fit$delta_grid, "cs_"),
      sem_delta(fit$alpha_delta[ell, lead, ], fit$delta_grid, "lead_"), row.names = NULL)
  }))
}
sem_coordinates <- function(snps) {
  clean <- sub("^chr", "", snps, ignore.case = TRUE)
  valid <- grepl("^([0-9]+|X|Y|M|MT)[:_][0-9]+", clean, ignore.case = TRUE)
  chromosome <- sub("[:_].*$", "", clean)
  position <- suppressWarnings(as.numeric(sub("^[^:_]+[:_]([0-9]+).*$", "\\1", clean)))
  chromosome[!valid] <- NA_character_; position[!valid] <- NA_real_
  data.frame(chromosome = toupper(chromosome), position = position)
}
sem_distance <- function(a, b) {
  co <- sem_coordinates(c(a, b))
  if (anyNA(co) || co$chromosome[1] != co$chromosome[2]) return(NA_real_)
  abs(diff(co$position))
}
sem_load_summary <- function(s, name, required = TRUE) {
  if (exists("sem_load_checkpoint_summary", mode = "function")) {
    x <- sem_load_checkpoint_summary(s, name)
    if (!is.null(x)) return(x)
  }
  path <- file.path(s$output_dir, paste0(name, ".rds"))
  if (!file.exists(path)) {
    if (name == "comparison_summary" && exists("sem_partial_case_summary", mode = "function")) {
      x <- sem_partial_case_summary(s)
      if (!is.null(x)) return(x)
    }
    if (!required) return(NULL)
    stop("Run the corresponding summary script first: missing ", path)
  }
  x <- readRDS(path)
  if (!identical(x$metadata$settings$iteration, s$iteration)) stop("Wrong summary iteration.")
  if (!identical(x$metadata$settings$results_root, s$results_root)) stop("Summary belongs to another results_root; rerun 01--03.")
  x
}
