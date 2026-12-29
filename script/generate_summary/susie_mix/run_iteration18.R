#!/usr/bin/env Rscript
# Run from the susie_mix root. See README.md for RCC pilot and array commands.
# The original scans and all EM metadata are read-only.
source("script/generate_summary/susie_mix/mix_snp.R")
source("script/generate_summary/susie_mix/mix_tracks.R")
source("script/analysis/generate_summary_results.R")
source("script/analysis/em_analysis_utils.R")

mix18_inputs <- function(datadir) {
  source("script/analysis/fit_mix_expression_plot_utils.R")
  data.table::setDTthreads(2)
  load_fit_mix_expression_inputs(
    file.path(datadir, "GTEx_Analysis_v8_Annotations_SubjectPhenotypesDS.txt.gz"),
    file.path(datadir, "GTEx_Analysis_v8_Annotations_SampleAttributesDS.txt.gz"),
    file.path(datadir, "GTEx_Analysis_2017-06-05_v8_RNASeQCv1.1.9_gene_reads.gct.gz"),
    file.path(datadir, "Homo_sapiens.GRCh38.103.chr.reformatted.collapse_only.gene.gtf.gz"),
    "script/scan_tissue_attempt/get_gene_annotations.R")
}

mix18_genotypes <- function(gene, inputs, context, datadir) {
  d <- prepare_fit_mix_gene_data(
    gene, inputs, context$baseline_dir, tempdir(), file.path(datadir, "plink2"),
    file.path(datadir, "GTEx_Analysis_2017-06-05_v8_WholeGenomeSeq_866Indiv"),
    cis_window = 5e5, min_maf_plink = 0, min_maf = .05, hwe_thresh = 1e-8)
  d$gene_results <- NULL
  function(tissue, x) {
    rec <- prepare_fit_mix_tissue_data(d, gene, tissue, x,
                                        min_samples = 50L, min_n_rec = 5L)
    rec$geno_for_counts[, x$add_predictor_map$snp, drop = FALSE]
  }
}

mix18_label <- function(df, gene, tissue) {
  data.frame(gene = rep(gene, nrow(df)), tissue = rep(tissue, nrow(df)),
             df, row.names = NULL)
}

mix18_pair <- function(x, gene, tissue, get_x, annotation = NULL, score = NULL, extra = NULL) {
  a <- x$add_predictor_map
  m <- x$mix_predictor_map
  validate_predictor_map(x$susie_add, a, "add_predictor_map")
  stopifnot(all(a$coding == "additive"), !anyDuplicated(a$snp),
            setequal(a$snp, m$snp), setequal(a$snp, m$snp[m$coding == "additive"]))
  # If neither fit has an active effect, both PIPs are all zero and no
  # genotype correlations are needed. This pair still counts in every denominator.
  active <- any(c(x$susie_add$V, x$weighted_fit_mix$V) > 1e-9)
  if (active) {
    X <- get_x(tissue, x)
    stopifnot(nrow(X) == x$n_ind, identical(colnames(X), a$snp))
    mix <- mix_snp_fit(x$weighted_fit_mix, match(m$snp, a$snp), m$coding, X,
                       details = TRUE, early_stop = TRUE)
    ref <- mix_snp_fit(x$susie_add, seq_len(ncol(X)), a$coding, X, early_stop = TRUE)
  } else {
    stopifnot(length(x$susie_add$V) == nrow(x$susie_add$alpha),
              length(x$weighted_fit_mix$V) == nrow(x$weighted_fit_mix$alpha))
    mix <- ref <- list(pip = setNames(numeric(nrow(a)), a$snp))
  }
  comparison <- mix_cs_overlap(mix$sets$cs, ref$sets$cs)
  counts <- data.frame(n_ind = x$n_ind, n_snps = nrow(a),
                       n_mix_before_purity = length(mix$all_cs),
                       n_add_before_purity = length(ref$all_cs), comparison$counts)
  out <- list(regions = counts, overlaps = comparison$pairs)
  if (active) {
    out$mix_cs <- mix$cs_summary
    out$additive_cs <- ref$cs_summary
    out$members <- subset(mix$members, retained)
    ids <- sort(unique(as.integer(unlist(c(mix$sets$cs, ref$sets$cs)))))
    out$snps <- mix$snps[ids, ]
    out$snps$additive_pip <- unname(ref$pip[ids])
    out$snps$additive_n_cs <- tabulate(as.integer(unlist(ref$sets$cs)), ncol(X))[ids]
  }
  if (!is.null(score)) {
    # Keep exact bin boundaries of the archived additive PIPs. In particular,
    # recomputing the product can round a nearly certain SNP to exactly one.
    saved <- x$susie_add$pip
    if (!is.null(saved)) {
      stopifnot(length(saved)==length(ref$pip),all(is.finite(saved)),
                all(saved>=0 & saved<=1),max(abs(as.numeric(saved)-ref$pip))<1e-7)
      ref$pip[] <- as.numeric(saved)
    }
    if (active) out$component_scores <- score(mix, ref, annotation)
  }
  if (!is.null(extra)) out <- c(out, extra(mix, ref, annotation, gene, tissue, x))
  if (!is.null(annotation)) out$pip_bins <- mix18_bins(mix, ref, annotation)
  lapply(out, mix18_label, gene = gene, tissue = tissue)
}

mix18_bind <- function(rows) {
  keys <- unique(unlist(lapply(rows, names)))
  setNames(lapply(keys, function(k) {
    df <- as.data.frame(data.table::rbindlist(lapply(rows, "[[", k), use.names = TRUE))
    rownames(df) <- NULL
    df
  }), keys)
}

mix18_gene <- function(gene, inputs, context, datadir, annotation, score = NULL, extra = NULL) {
  joined <- em_join_gene(file.path(context$iteration_dir, "results", paste0(gene, ".rds")),
                         context)
  if (!is.null(joined$error) || !length(joined))
    return(list(exclusions = data.frame(gene, tissue = NA_character_,
      reason = if (is.null(joined$error)) "No paired tissues" else as.character(joined$error))))
  # Delay PLINK extraction until a tissue actually needs dosage correlations.
  get_x <- NULL
  dosage <- function(tissue, x) {
    if (is.null(get_x)) get_x <<- mix18_genotypes(gene, inputs, context, datadir)
    get_x(tissue, x)
  }
  if (!is.null(annotation)) {
    snps <- unique(unlist(lapply(joined, function(x) x$add_predictor_map$snp)))
    annotation <- if (is.function(annotation)) annotation(snps) else
      matrix(annotation[data.table::data.table(snp = snps), on = "snp", value],
             ncol = 1L, dimnames = list(snps, "custom"))
  }
  out <- mix18_bind(lapply(names(joined), function(tissue)
    mix18_pair(joined[[tissue]], gene, tissue, dosage, annotation, score, extra)))
  errors <- attr(joined, "tissue_errors", exact = TRUE)
  if (length(errors)) out$exclusions <- data.frame(gene, tissue = names(errors),
                                                   reason = as.character(unlist(errors)))
  out
}

mix18_export <- function(rows, out) {
  dir.create(out, recursive = TRUE, showWarnings = FALSE)
  d <- rows$regions
  if (!NROW(d)) stop("No paired regions to report.")
  stopifnot(!anyDuplicated(d[c("gene", "tissue")]),
            sum(d$n_mix) == sum(rows$mix_cs$retained),
            sum(d$n_reference) == sum(rows$additive_cs$retained),
            sum(rows$members$is_lead) == sum(d$n_mix))
  fields <- c("n_mix_before_purity", "n_add_before_purity", "n_mix", "n_reference",
              "mix_overlapping", "reference_overlapping")
  rows$totals <- data.frame(pairs = nrow(d), as.list(colSums(d[fields])))
  thresholds <- c(.5, .6, .7, .8, .9, .95, .99)
  count <- function(cs)
    c(NROW(cs), vapply(thresholds, function(t) sum(cs$purity > t, na.rm = TRUE), numeric(1)))
  rows$purity_counts <- data.frame(cutoff = c("unfiltered", as.character(thresholds)),
                                   mix = count(rows$mix_cs), additive = count(rows$additive_cs))
  rows$purity_counts$difference <- with(rows$purity_counts, mix - additive)
  rows$purity_counts$pct_change <- with(rows$purity_counts,
    ifelse(additive > 0, 100 * difference / additive, NA_real_))
  if (NROW(rows$pip_bins)) {
    bins <- as.data.frame(data.table::as.data.table(rows$pip_bins)[,
      list(tested = sum(as.numeric(tested)), measured = sum(as.numeric(measured)),
           hits = sum(as.numeric(hits))), by = c("annotation", "model", "lower", "upper")])
    edges <- c(0, .001, .01, .1, .5, .9, 1)
    grid <- expand.grid(lower = edges, model = c("mix","additive"),
                        annotation = unique(bins$annotation), stringsAsFactors = FALSE)
    grid$upper <- c(edges[-1], 1)
    bins <- merge(grid, bins, all.x = TRUE)
    bins[is.na(bins$tested), c("tested","measured","hits")] <- 0
    stopifnot(all(with(bins, tapply(tested, list(model, annotation), sum)) ==
                    sum(as.numeric(d$n_snps))))
    bins$fraction <- with(bins, ifelse(measured > 0, hits / measured, NA_real_))
    bins$background <- with(bins, ave(hits, model, annotation, FUN = sum) /
                               ave(measured, model, annotation, FUN = sum))
    bins$background[!is.finite(bins$background)] <- NA_real_
    bins$fold <- with(bins, ifelse(background > 0, fraction / background, NA_real_))
    rows$pip_profile <- bins
  }
  for (key in names(rows))
    data.table::fwrite(rows[[key]], file.path(out, paste0(key, ".csv")))
  print(rows$totals)
  message("Results in ", out)
  invisible(rows$totals)
}

mix18_main <- function(args = commandArgs(TRUE)) {
  if (!length(args) || !args[1] %in% c("pilot", "run", "combine"))
    stop("Usage: run_iteration18.R pilot | run [worker workers] | combine")
  context <- em_analysis_context(".", 18L)
  manifest <- context$manifest
  chunks <- sort(unique(manifest$chunk))
  datadir <- Sys.getenv("GTEX_DATA_DIR", "/project2/mstephens/gtex")
  track <- Sys.getenv("MIX_SNP_TRACK", "")
  bed <- identical(track, "verified_bed")
  if (bed) spec <- mix18_bed_spec()
  if (!bed && nzchar(track)) track <- normalizePath(track, mustWork = TRUE)
  signature <- tools::md5sum(c("script/generate_summary/susie_mix/mix_snp.R",
    "script/generate_summary/susie_mix/mix_tracks.R",
    "script/generate_summary/susie_mix/run_iteration18.R",
    file.path(context$iteration_dir, c("manifest.csv", "priors.csv")),
    if (bed) spec$sources else if (nzchar(track)) track))
  if (anyNA(signature)) stop("Missing source file.")
  # Short path for Windows clients, with full checksums in each checkpoint.
  f <- tempfile()
  writeLines(unname(signature), f)
  key <- unname(tools::md5sum(f))
  out <- file.path("summary", "susie_mix", "iteration_018_snp", key)
  path <- function(i) file.path(out, "chunks", sprintf("chunk_%03d.rds", i))
  genes <- function(i) manifest$gene[manifest$chunk == i]
  if (args[1] == "combine") {
    missing <- chunks[!file.exists(path(chunks))]
    if (length(missing)) stop("Missing chunks: ", paste(missing, collapse = ", "))
    rows <- lapply(chunks, function(i) {
      x <- readRDS(path(i))
      stopifnot(identical(x$signature, signature), identical(x$genes, genes(i)))
      x$tables
    })
    tables <- file.path(out, "tables")
    result <- mix18_export(mix18_bind(rows), tables)
    if (nzchar(track)) {
      profile <- data.table::fread(file.path(tables, "pip_profile.csv"))
      # Also expose these small tables by model, annotation and scan key.
      for (m in c("mix", "additive")) for (ann in unique(profile$annotation)) {
        label <- if (m=="mix") "susie_mix" else "susie_1_0"
        kind <- if (ann=="phastcons_100way_element") "conservation" else "functional"
        path_out <- file.path("enrichment", label, kind, key)
        dir.create(path_out, recursive=TRUE, showWarnings=FALSE)
        data.table::fwrite(profile[model==m & annotation==ann],
                           file.path(path_out, paste0(ann, ".csv")))
      }
    }
    return(invisible(result))
  }
  if (args[1] == "run") {
    if (!length(args) %in% c(1L, 3L)) stop("Supply both worker and workers or neither.")
    shard <- if (length(args) == 3L) as.numeric(args[2:3]) else c(1, 1)
    stopifnot(all(is.finite(shard)), all(shard == floor(shard)),
              shard[1] >= 1, shard[1] <= shard[2], shard[2] <= length(chunks))
    chunks <- chunks[(seq_along(chunks) - 1) %% shard[2] == shard[1] - 1]
    chunks <- chunks[!file.exists(path(chunks))]
    if (!length(chunks)) return(message("All assigned chunks exist."))
  }
  annotation <- NULL
  if (bed) {
    annotation <- mix18_bed_reader(spec)
  } else if (nzchar(track)) {
    annotation <- readRDS(track)
    stopifnot(is.numeric(annotation) || is.logical(annotation),
      length(annotation) > 0L, !is.null(names(annotation)), !anyDuplicated(names(annotation)),
      !anyNA(names(annotation)), all(nzchar(names(annotation))),
      all(is.na(annotation) | annotation %in% 0:1))
    annotation <- data.table::data.table(snp = names(annotation), value = annotation,
                                          key = "snp")
  }
  inputs <- mix18_inputs(datadir)
  process <- function(gene) mix18_gene(gene, inputs, context, datadir, annotation)
  if (args[1] == "pilot") {
    for (gene in head(manifest$gene, 20L)) {
      one <- process(gene)
      if (NROW(one$regions) && sum(one$regions$n_mix) > 0)
        return(mix18_export(one, file.path(out, "pilot")))
    }
    stop("No high-purity MIX set found in the first 20 genes.")
  }
  dir.create(dirname(path(1)), recursive = TRUE, showWarnings = FALSE)
  for (i in chunks) {
    message("Chunk ", i, " of ", max(manifest$chunk))
    tables <- mix18_bind(lapply(genes(i), process))
    tmp <- tempfile(tmpdir = dirname(path(i)))
    saveRDS(list(signature = signature, genes = genes(i), tables = tables), tmp)
    if (!file.rename(tmp, path(i))) stop("Cannot save ", path(i))
  }
  message("Completed assigned chunks in ", out)
}

if (sys.nframe() == 0L) mix18_main()
