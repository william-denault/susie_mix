#!/usr/bin/env Rscript
# From the project root: Rscript .../followup.R both run
# Slurm uses separate prepare, extract, summarize and verify steps.
fu_methods <- if (identical(Sys.getenv("FU_METHODS", "both"), "npmle")) "npmle" else c("npmle", "unimodal")
stopifnot(Sys.getenv("FU_METHODS", "both") %in% c("both","npmle"))
fu_scopes <- c("all_reported", "purity_gt_0.5")
fu_code <- "script/analysis_slider_npmle_unimod"
fu_home <- "slider_fit_npmle_unimod"
fu_scripts <- c(file.path(fu_home, "runtime", c("slider_em_utils.R", "agreement_functions.R")),
                file.path(fu_code, c("followup_fits.R", "followup_enrichment.R",
                                     "followup_coloc.R", "followup_inputs.R", "followup_pip.R")))
for (f in fu_scripts) source(f)
if (!requireNamespace("data.table", quietly = TRUE)) stop("Install data.table in the analysis library")
data.table::setDTthreads(1L)

fu_csv <- function(x, path) {
  sem_atomic_write(path, function(p) data.table::fwrite(x, p, na = "NA"))
}

fu_stamp <- function(paths) {
  info <- file.info(paths)
  data.frame(path = unname(paths), bytes = info$size, mtime = as.numeric(info$mtime))
}

fu_config <- function() {
  number <- function(name, default) as.numeric(Sys.getenv(name, as.character(default)))
  config <- list(bootstrap = number("FU_BOOTSTRAP", 1000), seed = 1729L,
                 min_annotation_mass = number("FU_ANNOTATION_MASS", .8),
                 min_snps = number("FU_MIN_SNPS", 100), min_mass = number("FU_MIN_MASS", .9),
                 p1 = number("FU_P1", 1e-4), p2 = number("FU_P2", 1e-4),
                 p12 = number("FU_P12", 1e-5), h4_threshold = number("FU_H4", .8))
  fc_settings(config)
  stopifnot(is.finite(config$bootstrap), config$bootstrap >= 0,
            config$bootstrap == as.integer(config$bootstrap),
            config$min_annotation_mass >= 0, config$min_annotation_mass <= 1)
  config
}

fu_prepare <- function(mode, input, out) {
  home <- file.path(fu_home, "current")
  meta <- file.path(home, c("manifest.rds", "SCAN_COMPLETE.rds"))
  m <- readRDS(meta[1])
  gate <- readRDS(meta[2])
  genes <- as.data.frame(m$genes)
  stopifnot(isTRUE(gate$complete), length(m$run_id) == 1L, identical(m$run_id, gate$run_id),
            gate$n_genes == nrow(genes), length(m$tissues) > 0L, !anyDuplicated(m$tissues),
            all(c("index","gene","chromosome","tss") %in% names(genes)),
            !anyNA(genes$gene), !anyDuplicated(genes$gene), !anyDuplicated(genes$index),
            !any(grepl("[/\\\\]", genes$gene)), all(is.finite(genes$tss) & genes$tss > 0))
  genes$chromosome <- sub("^chr", "", genes$chromosome)
  stopifnot(all(genes$chromosome %in% c(1:22,"X","Y")))
  genes$locus <- paste0("chr", genes$chromosome, "_", (genes$tss - 1) %/% 1e6)
  loci <- file.path(input, "loci.csv")
  if (file.exists(loci)) {
    overrides <- fu_read(loci, c("gene","locus"), colClasses = "character")
    stopifnot(!anyDuplicated(overrides$gene), !anyNA(overrides$locus),
              all(nzchar(overrides$locus)), all(genes$gene %in% overrides$gene))
    genes$locus <- overrides$locus[match(genes$gene, overrides$gene)]
    meta <- c(meta, loci)
  }
  annotations <- gwas <- data.frame()
  if (mode != "coloc") {
    annotations <- fu_manifest(input, "annotations", genes$gene, m$tissues)
    meta <- c(meta, file.path(input, "annotations.csv"), annotations$path)
    mpra <- file.path(input, "mpra_annotations.csv")
    use_mpra <- Sys.getenv("FU_MPRA", "auto")
    stopifnot(use_mpra %in% c("1","0","auto"))
    if (use_mpra == "1" || (use_mpra == "auto" && file.exists(mpra))) {
      assays <- fu_manifest(input, "annotations", genes$gene, m$tissues, basename(mpra))
      if (any(assays$annotation %in% annotations$annotation) || any(assays$missing != "unknown"))
        stop("MPRA annotation names overlap the main panel or have an invalid missing policy")
      annotations <- data.table::rbindlist(list(annotations, assays), use.names = TRUE, fill = TRUE)
      annotations <- as.data.frame(annotations)
      meta <- c(meta, mpra, assays$path)
    }
  }
  if (mode != "enrichment") {
    gw_dir <- Sys.getenv("FU_GWAS_DIR", "")
    if (!nzchar(gw_dir)) {
      latest <- file.path(input, "latest_gwas.txt")
      gw_dir <- if (!file.exists(file.path(input, "gwas.csv")) && file.exists(latest))
        readLines(latest, n = 1) else input
    }
    gwas <- fu_manifest(gw_dir, "gwas", genes$gene, m$tissues)
    meta <- c(meta, file.path(gw_dir, "gwas.csv"), gwas$path)
  }
  genes$n_gwas_traits <- tabulate(match(gwas$gene, genes$gene), nbins = nrow(genes))
  genes$included <- mode != "coloc" | genes$n_gwas_traits > 0L
  fu_csv(genes, file.path(out, "gene_inventory.csv"))
  genes <- genes[genes$included, , drop = FALSE]
  genes <- genes[order(genes$chromosome, genes$tss, genes$index), , drop = FALSE]
  if (!nrow(genes)) stop("No target genes")
  genes$file <- sprintf("gene_%06d.rds", genes$index)
  for (method in fu_methods)
    genes[[method]] <- file.path(home, method, "iteration_001", "results", genes$file)
  genes$additive <- file.path("results", paste0(genes$gene, ".rds"))
  meta <- unique(c(meta, fu_scripts, file.path(fu_code, "followup.R")))
  stamps <- fu_stamp(meta)
  signature <- tools::md5sum(meta)
  if (anyNA(signature)) stop("Missing or unreadable input")
  fits <- fu_stamp(unlist(genes[c(fu_methods, "additive")], use.names = FALSE))
  if (anyNA(head(fits$bytes, length(fu_methods)*nrow(genes))) || all(is.na(tail(fits$bytes, nrow(genes)))))
    stop("Missing Slider fits or no additive results found. Check current/ and results/.")
  # Each block covers a single chromosome, limiting RAM for large annotation tracks.
  blocks <- unname(unlist(lapply(split(seq_len(nrow(genes)), genes$chromosome),
    function(i) split(i, ceiling(seq_along(i) / 24L))), recursive = FALSE))
  plan <- list(mode = mode, config = fu_config(), project = normalizePath(".", winslash = "/"),
               genes = genes, tissues = m$tissues, run_id = m$run_id, blocks = blocks, methods = fu_methods,
               annotations = annotations, gwas = gwas, stamps = stamps, signature = signature, fits = fits)
  tmp <- tempfile(tmpdir = out)
  on.exit(unlink(tmp), add = TRUE)
  saveRDS(plan, tmp, compress = FALSE, version = 2)
  plan$key <- unname(tools::md5sum(tmp))
  plan$dir <- file.path(out, plan$key)
  if (nrow(annotations))
    fu_index_tracks(annotations, file.path(plan$dir, "tracks"), unique(genes$chromosome))
  if (!identical(fu_stamp(meta), stamps)) stop("Input changed while indexing")
  fu_csv(cbind(stamps, md5 = unname(signature)), file.path(plan$dir, "inputs.csv"))
  fu_csv(as.data.frame(plan$config), file.path(plan$dir, "settings.csv"))
  fu_csv(fits, file.path(plan$dir, "fit_inventory.csv"))
  if (nrow(annotations)) fu_csv(annotations, file.path(plan$dir, "annotations.csv"))
  if (nrow(gwas)) fu_csv(gwas, file.path(plan$dir, "gwas.csv"))
  sem_save(plan, file.path(out, "plan.rds"))
  message("Prepared ", length(blocks), " blocks, ", nrow(genes), " genes, ", plan$dir)
  plan
}

fu_stack <- function(pieces) {
  keys <- unique(unlist(lapply(pieces, names), use.names = FALSE))
  setNames(lapply(keys, function(key) data.table::rbindlist(
    lapply(pieces, "[[", key), use.names = TRUE, fill = TRUE)), keys)
}

fu_score <- function(r, annotations, gwas, config) {
  out <- list(regions = r$audit)
  if (!nrow(r$signals)) return(out)
  out$signals <- data.frame(r[c("gene","tissue","method","locus")], r$signals, row.names = NULL)
  if (length(annotations)) out <- c(out, fe_analyze(r, annotations, config))
  if (length(gwas)) out <- c(out, fc_analyze(r, gwas, config))
  # Look up annotations at the conditional H4 winners, which can differ from
  # the two marginal eQTL leads. Keep missing measurements explicitly unknown.
  if (length(annotations) && NROW(out$coloc_changes)) {
    z <- out$coloc_changes[which(out$coloc_changes$switched)]
    if (nrow(z)) {
      a <- match(z$additive_top_snp, r$snps)
      b <- match(z$slider_top_snp, r$snps)
      out$switch_annotations <- data.table::rbindlist(lapply(names(annotations), function(label) {
        v <- annotations[[label]]
        cbind(z, annotation = label, additive_A = v[a], slider_A = v[b], delta_annotation = v[b] - v[a])
      }))
    }
  }
  out
}

fu_gene <- function(plan, i, tracks) {
  g <- plan$genes[i, ]
  rows <- plan$gwas[plan$gwas$gene == g$gene, , drop = FALSE]
  evidence <- fu_gwas(rows, g$chromosome)
  baseline <- if (file.exists(g$additive)) readRDS(g$additive) else list()
  if (!is.list(baseline) || (length(baseline) &&
      (is.null(names(baseline)) || anyDuplicated(names(baseline)) || anyNA(names(baseline)))))
    stop("Invalid baseline file: ", g$additive)
  per_method <- lapply(fu_methods, function(method) {
    # Reused checkpoints can have an earlier run ID inside the fit. The
    # current scan's completion receipt identifies the active run and prior.
    receipt <- file.path(fu_home, "current", method, "receipts", g$file)
    if (file.exists(receipt)) {
      proof <- readRDS(receipt)
      info <- file.info(g[[method]])
      stopifnot(isTRUE(proof$complete), identical(proof$run_id, plan$run_id),
                identical(proof$method, method), proof$index == g$index,
                proof$gene == g$gene, info$size == proof$size, as.numeric(info$mtime) == proof$mtime)
    }
    z <- sem_read_gene(g[[method]], list(gene_index = g, iteration = "iteration_001"))
    if (!identical(attr(z, "gene"), g$gene) || !setequal(names(z), plan$tissues))
      stop("Unexpected Slider checkpoint: ", g[[method]])
    tissues <- union(names(z), names(baseline))
    per_tissue <- lapply(tissues, function(tissue) {
      region <- function(cut = NULL) ff_region(g$gene, tissue, method, baseline[[tissue]],
                                              z[[tissue]], g$locus, min_purity = cut,
                                              include_pip = is.null(cut) && length(tracks) > 0L)
      all <- region()
      ann_all <- ann <- fu_annotate(all, tracks, g$chromosome)
      x <- fu_score(all, ann, evidence, plan$config)
      if (any(!is.finite(all$signals$purity) | all$signals$purity <= .5)) {
        high <- region(.5)
        if (!identical(all$snps, high$snps)) ann <- fu_annotate(high, tracks, g$chromosome)
        y <- fu_score(high, ann, evidence, plan$config)
      } else y <- x
      x$pip_counts <- fp_count(all, ann_all)
      x$mpra_hits <- fp_mpra(all, ann_all)
      list(x, y)
    })
    lapply(1:2, function(scope) fu_stack(lapply(per_tissue, "[[", scope)))
  })
  lapply(1:2, function(scope) fu_stack(lapply(per_method, "[[", scope)))
}

fu_block_path <- function(plan, scope, b) {
  file.path(plan$dir, fu_scopes[scope], "blocks", sprintf("b%05d.rds", b))
}

fu_check <- function(plan, ids = NULL) {
  if (is.null(ids) && (!identical(plan$project, normalizePath(".", winslash = "/")) ||
      !identical(plan$stamps, fu_stamp(plan$stamps$path)))) stop("Inputs or scripts changed. Re-run prepare.")
  if (is.null(ids)) return(invisible(TRUE))
  which_files <- as.vector(outer(ids, (0:length(plan$methods)) * nrow(plan$genes), "+"))
  snap <- plan$fits[which_files, ]
  rownames(snap) <- NULL
  if (!identical(snap, fu_stamp(snap$path))) stop("Saved fits changed. Re-run prepare.")
}

fu_extract <- function(plan, worker, workers) {
  stopifnot(worker >= 1L, worker <= workers)
  chr <- NULL
  for (b in seq_along(plan$blocks)) {
    if ((b - 1L) %% workers + 1L != worker) next
    ids <- plan$blocks[[b]]
    files <- fu_block_path(plan, 1:2, b)
    if (all(file.exists(files))) next
    message("Block ", b, "/", length(plan$blocks), " starting at ", plan$genes$gene[ids[1]])
    fu_check(plan, ids)
    chrom <- plan$genes$chromosome[ids[1]]
    if (!identical(chrom, chr)) {
      tracks <- fu_tracks(plan$annotations, file.path(plan$dir, "tracks"), chrom)
      chr <- chrom
    }
    parts <- lapply(ids, function(i) tryCatch(fu_gene(plan, i, tracks), error = function(e)
      stop("Gene ", plan$genes$gene[i], " failed: ", conditionMessage(e), call. = FALSE)))
    fu_check(plan, ids)
    for (k in 1:2) {
      tables <- fu_stack(lapply(parts, "[[", k))
      if (NROW(tables$pip_counts)) {
        tables$pip_loci <- fp_collapse(tables$pip_counts, "locus")
        tables$pip_tissues <- fp_collapse(tables$pip_counts, "tissue")
        tables$pip_counts <- NULL
      }
      sem_save(list(key = plan$key, ids = ids, tables = tables), files[k])
    }
    rm(parts, tables)
    gc(FALSE)
  }
  message("Finished worker ", worker, " of ", workers)
}

fu_summarize <- function(plan, k) {
  folder <- file.path(plan$dir, fu_scopes[k])
  sets <- lapply(seq_along(plan$blocks), function(b) {
    path <- fu_block_path(plan, k, b)
    if (!file.exists(path)) stop("Unfinished extraction block ", b)
    d <- readRDS(path)
    stopifnot(identical(d$key, plan$key), identical(d$ids, plan$blocks[[b]]))
    d$tables
  })
  tables <- fu_stack(sets)
  rm(sets)
  gc(FALSE)
  audit <- tables$regions
  if (k != 1L) audit[, pip_status := "not_requested"]
  signals <- tables$signals
  stopifnot(!anyDuplicated(audit, by = c("gene","tissue","method")),
            setequal(audit$gene, plan$genes$gene),
            nrow(audit) >= nrow(plan$genes)*length(plan$tissues)*length(fu_methods),
            sum(audit$n_additive, audit$n_slider, na.rm = TRUE) == NROW(signals))
  tables$fit_counts <- audit[, list(n_regions = .N, additive_cs = sum(n_additive, na.rm = TRUE),
    slider_cs = sum(n_slider, na.rm = TRUE), shared_pairs = sum(n_matched_cs, na.rm = TRUE),
    missing_lbf = sum(n_lbf_unavailable)), by = list(method, status, sample_check,
      additive_status, slider_status)]
  if (NROW(signals)) {
    tables$signal_counts <- signals[, list(n_cs = .N, genes = data.table::uniqueN(gene),
      changed_leads = sum(changed_lead, na.rm = TRUE), lead_ties = sum(lead_tied),
      additional_cs = sum(additional), clean_additional_cs = sum(clean_additional)),
      by = list(method, model, class, lbf_status)]
  }
  summaries <- c(fe_summarize(tables, plan$config), fc_summarize(tables, plan$config),
                 fp_summarize(tables, plan$config), fp_mpra_summary(tables$mpra_hits))
  tables$mpra_hits <- tables$pip_loci <- tables$pip_tissues <- NULL
  # These four cases are a view of the full results, never an inclusion filter.
  if (NROW(tables$coloc_pairs)) {
    summaries$coloc_coverage <- tables$coloc_pairs[, list(attempted = .N,
      usable_bf = sum(lbf_status == "ok"), assessed = sum(status == "ok"),
      unique_genes = data.table::uniqueN(gene[status == "ok"])), by = list(method, model)]
    focus <- c("ERAP2","HLA-DQA2","NPIPB2","RHD")
    summaries$example_pairs <- tables$coloc_pairs[gene %in% focus]
    if (NROW(tables$coloc_changes)) summaries$example_changes <- tables$coloc_changes[gene %in% focus]
  }
  all <- c(tables, summaries)
  for (m in plan$methods) {
    dest <- if (m == "npmle") "primary_npmle_vs_susie1.0" else "sensitivity_unimodal_vs_susie1.0"
    for (nm in c(names(summaries), "switch_annotations", "signal_counts", "fit_counts")) {
      d <- all[[nm]]
      if ("method" %in% names(d)) fu_csv(d[d$method == m, ], file.path(folder, dest, paste0(nm, ".csv")))
    }
  }
  for (name in names(all))
    fu_csv(all[[name]], file.path(folder, paste0(name, ".csv")))
  stats <- data.frame(scope = fu_scopes[k], genes = nrow(plan$genes), gene_tissue_comparisons = nrow(audit),
    comparable = sum(audit$status == "comparable"),
    pip_comparable = sum(audit$pip_status == "ok"),
    pip_missing = sum(audit$pip_status == "missing_or_invalid_pip"),
    invalid_fit_regions = sum(audit$additive_status == "invalid_fit" | audit$slider_status == "invalid_fit"),
    signals = NROW(signals), shared_pairs = sum(audit$n_matched_cs, na.rm = TRUE),
    annotation_rows = NROW(tables$enrichment_signals),
    scored_rows = sum(is.finite(tables$enrichment_signals$score)),
    gwas_genes = sum(plan$genes$n_gwas_traits > 0),
    coloc_pairs = NROW(tables$coloc_pairs), coloc_assessed = sum(tables$coloc_pairs$status == "ok"),
    supported_matched_switches = sum(tables$coloc_changes$comparison == "matched" &
                                      tables$coloc_changes$supported_switch, na.rm = TRUE))
  print(stats)
  sem_save(list(key = plan$key, stats = stats, files = names(all)), file.path(folder, "summary.rds"))
}

fu_verify <- function(plan, out) {
  fu_check(plan, seq_len(nrow(plan$genes)))
  if (!identical(tools::md5sum(plan$stamps$path), plan$signature)) stop("Changed external evidence or scripts")
  totals <- do.call(rbind, lapply(fu_scopes, function(scope) {
    folder <- file.path(plan$dir, scope)
    d <- readRDS(file.path(folder, "summary.rds"))
    stopifnot(identical(plan$key, d$key), identical(d$stats$scope, scope),
              all(file.exists(file.path(folder, paste0(d$files, ".csv")))))
    d$stats
  }))
  fu_csv(totals, file.path(plan$dir, "run_summary.csv"))
  print(totals)
  if (any(totals$invalid_fit_regions > 0)) warning("Invalid fits excluded. Inspect regions.csv.")
  if (totals$pip_missing[1] > 0)
    warning("Some comparable regions lacked valid marginal PIPs. Check regions.csv and run_summary.csv.")
  if (plan$mode != "enrichment" && !totals$coloc_assessed[1])
    stop("No eligible coloc pairs. Inspect regions.csv, signal_counts.csv and any coloc_audit.csv.")
  if (plan$mode != "enrichment") {
    coverage <- fu_read(file.path(plan$dir, fu_scopes[1], "coloc_coverage.csv"), "usable_bf")
    if (any(coverage$usable_bf == 0)) stop("A model supplied no usable BFs. Inspect signal_counts.csv.")
    if (nrow(coverage) < 2L*length(plan$methods) || any(coverage$assessed == 0))
      warning("Incomplete model coverage. Inspect coloc_coverage.csv.")
  }
  if (plan$mode != "coloc" && !totals$scored_rows[1])
    stop("No eligible annotation scores. Check annotation coverage and GRCh38 IDs.")
  sem_atomic_write(file.path(out, "latest_verified.txt"), function(f) writeLines(plan$dir, f))
  message("Verified ", plan$dir)
}

fu_main <- function(args) {
  if (length(args) < 2L || !args[1] %in% c("both","enrichment","coloc") ||
      !args[2] %in% c("run","prepare","extract","summarize","verify"))
    stop("Usage: followup.R <enrichment|coloc|both> <run|prepare|extract|summarize|verify> [task] [tasks]")
  mode <- args[1]
  phase <- args[2]
  input <- Sys.getenv("FU_INPUT", "data/slider_enrichment_coloc")
  out <- file.path(Sys.getenv("FU_OUT", file.path(fu_home, "summaries", "followup")), mode)
  plan <- if (phase %in% c("run","prepare")) fu_prepare(mode, input, out) else readRDS(file.path(out, "plan.rds"))
  stopifnot(identical(plan$mode, mode), identical(plan$methods, fu_methods))
  fu_check(plan)
  if (phase == "run") {
    fu_extract(plan, 1L, 1L)
    for (k in 1:2) fu_summarize(plan, k)
    fu_verify(plan, out)
  }
  if (phase == "extract") fu_extract(plan, as.integer(args[3]), as.integer(args[4]))
  if (phase == "summarize") fu_summarize(plan, as.integer(args[3]))
  if (phase == "verify") fu_verify(plan, out)
}

if (sys.nframe() == 0L) fu_main(commandArgs(trailingOnly = TRUE))
