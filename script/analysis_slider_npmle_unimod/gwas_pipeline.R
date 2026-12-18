#!/usr/bin/env Rscript
# Freeze TSS windows before looking at trait statistics or either QTL model.
gp_code <- "script/analysis_slider_npmle_unimod"
source(file.path(gp_code, "finemap_gwas.R"))
source(file.path(gp_code, "followup_inputs.R"))

gp_design <- function(home, root) {
  m <- readRDS(file.path(home, "manifest.rds"))
  gate <- readRDS(file.path(home, "SCAN_COMPLETE.rds"))
  genes <- as.data.frame(m$genes)
  stopifnot(isTRUE(gate$complete), length(m$run_id) == 1L, identical(gate$run_id, m$run_id),
            gate$n_genes == nrow(genes), all(c("index","gene","chromosome","tss") %in% names(genes)),
            !anyNA(genes$gene), !anyDuplicated(genes$gene), !anyDuplicated(genes$index),
            all(is.finite(genes$tss) & genes$tss > 0), all(is.finite(genes$index)))
  csv <- function(k) strsplit(Sys.getenv(k), ",", fixed = TRUE)[[1]]
  traits <- csv("GWAS_TRAITS")
  chroms <- csv("GWAS_CHROMS")
  shards <- as.integer(Sys.getenv("GWAS_SHARDS", "1"))
  cis <- m$settings$cis_window
  if (is.null(cis)) cis <- 500000
  width <- cis + as.numeric(Sys.getenv("GWAS_PADDING", "100000"))
  stopifnot(length(width) == 1L, is.finite(width), width >= cis, width == floor(width),
            length(traits) > 0L, all(grepl("^[a-zA-Z0-9_]+$", traits)), !anyDuplicated(traits),
            length(chroms) > 0L, all(chroms %in% 1:22), !anyDuplicated(chroms), shards > 0)
  genes$chromosome <- gm_chrom(genes$chromosome)
  g <- genes[genes$chromosome %in% chroms, ]
  stopifnot(setequal(g$chromosome, chroms))
  targets <- data.frame(gene = as.character(g$gene), chromosome = g$chromosome,
                        start = pmax(1, g$tss - width), end = g$tss + width,
                        region_id = sprintf("gene_%06d", g$index))
  rownames(targets) <- NULL
  bfile <- Sys.getenv("GWAS_LD_BFILE")
  keep <- Sys.getenv("GWAS_LD_KEEP")
  if (nzchar(bfile)) {
    if (Sys.getenv("GWAS_LD_BUILD") != "GRCh38" || Sys.getenv("GWAS_LD_ANCESTRY") != "EUR")
      stop("Declare GWAS_LD_BUILD=GRCh38 and GWAS_LD_ANCESTRY=EUR for the external panel")
    paths <- vapply(chroms, function(x) gsub("{chr}", x, bfile, fixed = TRUE), "")
    gm_stamp(c(unlist(lapply(unique(paths), paste0, c(".bed", ".bim", ".fam"))), if (nzchar(keep)) keep))
  } else if (nzchar(keep)) stop("Use GWAS_LD_KEEP with GWAS_LD_BFILE")
  plink <- ""
  if (!nzchar(bfile)) {
    plink <- Sys.getenv("GWAS_PLINK2")
    if (!nzchar(plink)) {
      options <- c(Sys.which("plink2"), file.path(m$ready$datadir, "plink2"))
      plink <- options[nzchar(options) & file.access(options, 1) == 0][1]
    }
    if (is.na(plink) || file.access(plink, 1) != 0)
      stop("Set GWAS_PLINK2 to an executable PLINK 2 path for LD preparation")
    plink <- normalizePath(plink, winslash = "/", mustWork = TRUE)
  }
  versions <- vapply(c("data.table", "susieR"), function(pkg) {
    if (!requireNamespace(pkg, quietly = TRUE)) stop("Missing ", pkg, ". Set GWAS_R_LIBRARY.")
    as.character(getNamespaceVersion(pkg))
  }, "")
  if (!all(c("susie_rss","estimate_s_rss") %in% getNamespaceExports("susieR")))
    stop("Need susieR with susie_rss and estimate_s_rss. Set GWAS_R_LIBRARY.")
  list(scan = m$run_id, root = root, targets = targets, traits = traits, chroms = chroms,
       shards = shards, config = gm_config(), bfile = bfile, keep = keep, plink = plink,
       packages = versions, code = tools::md5sum(file.path(gp_code, c("finemap_gwas.R",
           "gwas_pipeline.R","prepare_gwas_stats.py","prepare_gwas_ld.py"))))
}

gp_prepare <- function(run, plan) {
  path <- file.path(run, "plan.rds")
  dest <- file.path(run, "targets.csv")
  if (file.exists(path)) {
    old <- readRDS(path)
    if (!identical(old$plan, plan) || !identical(old$targets, tools::md5sum(dest)))
      stop("Existing GWAS run has a different configuration or targets. Set a new GWAS_RUN.")
  } else {
    gm_publish(dest, plan$targets, csv = TRUE)
    gm_publish(path, list(plan = plan, targets = tools::md5sum(dest)))
  }
  writeLines(plan$plink, file.path(run, "plink.path"))
  print(plan$packages)
  print(plan$config)
  message(nrow(plan$targets), " windows per trait across ", length(plan$chroms), " chromosomes")
}

gp_collect <- function(run, plan) {
  snapshot <- readRDS(file.path(run, "plan.rds"))
  stopifnot(identical(plan, snapshot$plan),
            identical(snapshot$targets, tools::md5sum(file.path(run, "targets.csv"))))
  tasks <- expand.grid(trait = plan$traits, chr = plan$chroms, worker = seq_len(plan$shards),
                       stringsAsFactors = FALSE)
  audit <- data.table::rbindlist(lapply(seq_len(nrow(tasks)), function(i) {
    job <- tasks[i, ]
    file <- file.path(run, "audit", job$trait, sprintf("chr%s_worker%d.csv", job$chr, job$worker))
    x <- data.table::fread(file = file, na.strings = "NA", colClasses = c(
      gene = "character", trait = "character", chromosome = "character", path = "character",
      region_id = "character", status = "character"))
    g <- plan$targets[plan$targets$chromosome == job$chr, ]
    g <- g[(seq_len(nrow(g)) - 1L) %% plan$shards == job$worker - 1L, ]
    if (!identical(g$gene, x$gene) || !identical(g$region_id, x$region_id) ||
        !all(x$chromosome == job$chr & x$trait == job$trait &
             x$start == g$start & x$end == g$end & x$screen_p == plan$config$screen_p))
      stop("Missing or inconsistent windows in ", file)
    x
  }), use.names = TRUE)
  stopifnot(nrow(audit) == length(plan$traits)*nrow(plan$targets),
            !anyDuplicated(audit, by = c("trait","gene")), !anyNA(audit$status))
  gm_publish(file.path(run, "gwas_audit.csv"), audit, csv = TRUE)
  totals <- audit[, list(windows = .N), by = list(trait, status)]
  gm_publish(file.path(run, "gwas_counts.csv"), totals, csv = TRUE)
  print(totals)
  if (any(audit$status %in% c("pending", "error", ""))) stop("Incomplete GWAS audit")
  ok <- audit[status == "ok"]
  if (!nrow(ok)) stop("No usable GWAS signals. Inspect gwas_audit.csv before running coloc.")
  for (i in seq_len(nrow(ok))) {
    f <- file.path(run, "fits", ok$trait[i], ok$region_id[i], "gwas_bfs.rds")
    stopifnot(identical(f, ok$path[i]))
    obj <- readRDS(f)
    stopifnot(identical(obj$trait, ok$trait[i]), identical(obj$region_id, ok$region_id[i]),
              identical(obj$build, "GRCh38"), nrow(obj$lbf) == ok$n_cs[i],
              ncol(obj$lbf) == ok$n_analyzed[i], all(is.finite(obj$lbf)),
              all(startsWith(colnames(obj$lbf), paste0(ok$chromosome[i], ":"))))
    fu_gwas_rds(f)
  }
  index <- ok[, list(gene, trait, format = "susie_rss", path, build = "GRCh38")]
  gm_publish(file.path(run, "gwas.csv"), index, csv = TRUE)
  tmp <- tempfile(tmpdir = plan$root)
  writeLines(run, tmp)
  if (!file.rename(tmp, file.path(plan$root, "latest_gwas.txt"))) stop("Cannot publish GWAS run path")
  if (any(!plan$traits %in% ok$trait))
    warning("No usable GWAS components for ", paste(setdiff(plan$traits, ok$trait), collapse = ", "))
  invisible(index)
}

if (sys.nframe() == 0L) {
  args <- commandArgs(trailingOnly = TRUE)
  stopifnot(length(args) == 3L, args[1] %in% c("prepare","collect"))
  root <- normalizePath(args[2], winslash = "/", mustWork = TRUE)
  run <- normalizePath(args[3], winslash = "/", mustWork = TRUE)
  plan <- gp_design("slider_fit_npmle_unimod/current", root)
  data.table::setDTthreads(1L)
  if (args[1] == "prepare") gp_prepare(run, plan) else gp_collect(run, plan)
}
