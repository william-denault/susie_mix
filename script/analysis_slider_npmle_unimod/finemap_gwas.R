#!/usr/bin/env Rscript
# One worker for a chromosome and trait. The GWAS fit is shared across tissues
# and eQTL analyses. No eQTL associations enter this file.
gm_config <- function() {
  number <- function(k, default) as.numeric(Sys.getenv(k, as.character(default)))
  cfg <- list(screen_p = number("GWAS_SCREEN_P", 5e-8), max_s = number("GWAS_MAX_S", .1),
              min_coverage = number("GWAS_MIN_LD_FRAC", .8),
              max_snps = number("GWAS_MAX_SNPS", 10000), min_snps = 100L,
              min_samples = 100L, maf = .01, info = .8, missing = .05,
              freq_diff = .2, min_n_ratio = .8, L = 10L, max_iter = 1000L, seed = 1729L)
  stopifnot(all(is.finite(unlist(cfg))), cfg$screen_p > 0, cfg$screen_p <= 1,
            cfg$max_s > 0, cfg$max_s <= 1, cfg$min_coverage > 0, cfg$min_coverage <= 1,
            cfg$max_snps >= cfg$min_snps, cfg$max_snps == as.integer(cfg$max_snps))
  cfg
}

gm_publish <- function(path, object, csv = FALSE) {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  tmp <- tempfile(".writing-", tmpdir = dirname(path))
  on.exit(unlink(tmp))
  if (csv) data.table::fwrite(object, tmp, na = "NA") else saveRDS(object, tmp)
  if (!file.rename(tmp, path)) stop("Cannot publish ", path)
}

gm_stamp <- function(paths) {
  p <- normalizePath(paths, winslash = "/", mustWork = TRUE)
  f <- file.info(p)
  stopifnot(!anyNA(f$size), !any(f$isdir))
  data.frame(path = p, size = f$size, mtime = as.numeric(f$mtime))
}

gm_chrom <- function(x) sub("^chr", "", x, ignore.case = TRUE)

gm_gwas <- function(path, chr) {
  alleles <- c("effect_allele", "other_allele")
  values <- c("position","beta","se","n","info","eaf")
  # Keep the source P for audit only. Use beta and SE from the same model.
  g <- data.table::fread(file = path, sep = "\t", header = TRUE, na.strings = c("NA",""),
    select = c("chromosome", alleles, values, "p"), colClasses = list(character = c("chromosome", alleles)))
  if (!all(c("chromosome", alleles, values, "p") %in% names(g)) ||
      anyNA(g$chromosome) || any(gm_chrom(g$chromosome) != chr)) stop("Wrong GWAS schema or chromosome")
  for (field in values) {
    x <- g[[field]]
    if (length(x) && !is.numeric(x) && !all(is.na(x))) stop("Invalid numeric field ", field)
    data.table::set(g, j = field, value = as.numeric(x))
  }
  if (any(!is.finite(g$position) | g$position < 1 | g$position != floor(g$position)))
    stop("Invalid GRCh38 coordinates")
  data.table::setorder(g, position)
  g
}

# BED variant-major code 00/01/10/11 is A1/A1, missing, A1/A2, A2/A2.
# This table decodes four samples from each byte, least significant pair first.
gm_decode <- vapply(0:255, function(byte)
  c(2, NA_real_, 1, 0)[1L + bitwAnd(bitwShiftR(byte, c(0L,2L,4L,6L)), 3L)], numeric(4))

gm_reference <- function(prefix, keep, chr, cfg) {
  bed <- paste0(prefix, ".bed")
  bim <- paste0(prefix, ".bim")
  donors <- data.table::fread(file = paste0(prefix, ".fam"), header = FALSE, select = 1:2,
                              colClasses = "character", na.strings = NULL)
  sample_key <- paste(donors[[1]], donors[[2]])
  if (anyDuplicated(sample_key)) stop("Nonunique reference FID/IID")
  ids <- seq_along(sample_key)
  if (nzchar(keep)) {
    k <- data.table::fread(file = keep, header = FALSE, colClasses = "character", na.strings = NULL)
    if (ncol(k) != 2L) stop("GWAS_LD_KEEP needs FID and IID")
    if (k[[1]][1L] %in% c("FID","#FID") && k[[2]][1L] == "IID") k <- k[-1L]
    ids <- match(paste(k[[1]], k[[2]]), sample_key)
    if (anyNA(ids) || anyDuplicated(ids)) stop("Unknown or repeated FID/IID in GWAS_LD_KEEP")
  }
  if (length(ids) < cfg$min_samples) stop("Too few reference samples")
  width <- ceiling(nrow(donors) / 4)
  n <- ncol(data.table::fread(file = bim, header = FALSE, nrows = 1L))
  if (!n %in% c(5L,6L)) stop("Unexpected BIM format")
  b <- data.table::fread(file = bim, header = FALSE, select = c(1L, (n-2L):n),
                         colClasses = list(character = c(1L,n-1L,n)))
  if (file.size(bed) != 3 + width * nrow(b) ||
      !identical(readBin(bed, "raw", 3L), as.raw(c(108,27,1))))
    stop("Inconsistent BED/BIM/FAM, expected variant-major PLINK BED")
  data.table::setnames(b, c("chrom","position","a1","a2"))
  b[["record"]] <- seq_len(nrow(b))
  bases <- c("A","C","G","T")
  b <- b[gm_chrom(chrom) == chr & a1 %in% bases & a2 %in% bases & a1 != a2 & position > 0]
  if (!nrow(b)) stop("Missing LD chromosome ", chr)
  data.table::setorder(b, position)
  list(bim = b, bed = bed, width = width, ids = ids)
}

gm_dosage <- function(ref, records) {
  # Read small blocks directly from the binary reference. Keep the original
  # BIM row numbers even when the file mixes chromosomes or variants are reordered.
  f <- file(ref$bed, open = "rb")
  on.exit(close(f))
  x <- matrix(NA_real_, length(ref$ids), length(records))
  ord <- order(records)
  step <- max(1L, floor(8e6 / ref$width))
  block <- (records[ord] - 1) %/% step
  for (idx in split(ord, block)) {
    lo <- records[idx[1L]]
    count <- records[tail(idx, 1L)] - lo + 1
    seek(f, 3 + (lo - 1) * ref$width, "start")
    raw <- readBin(f, "raw", count * ref$width)
    if (length(raw) != count * ref$width) stop("Truncated BED block")
    dim(raw) <- c(ref$width, count)
    bytes <- as.integer(raw[, records[idx] - lo + 1, drop = FALSE])
    dosage <- gm_decode[, bytes + 1L, drop = FALSE]
    dim(dosage) <- c(4 * ref$width, length(idx))
    x[, idx] <- dosage[ref$ids, , drop = FALSE]
  }
  x
}

gm_key <- function(chr, pos, a, b) {
  paste(chr, as.integer(pos), pmin(a,b), pmax(a,b), sep = ":")
}

gm_clean <- function(g, chr, cfg) {
  a <- g$effect_allele
  b <- g$other_allele
  key <- gm_key(chr, g$position, a, b)
  dup <- duplicated(key) | duplicated(key, fromLast = TRUE)
  bases <- c("A","C","G","T")
  pal <- paste0(pmin(a,b), pmax(a,b)) %in% c("AT", "CG")
  ok <- a %in% bases & b %in% bases & a != b & !dup & !pal &
    (is.na(g$info) | g$info >= cfg$info) & (is.na(g$eaf) |
    (g$eaf > cfg$maf & g$eaf < 1 - cfg$maf)) &
    is.finite(g$beta) & is.finite(g$se) & g$se > 0 & is.finite(g$beta/g$se)
  d <- g[which(ok)]
  d[["key"]] <- key[which(ok)]
  d
}

gm_align <- function(g, b, chr, ref, cfg) {
  key <- gm_key(chr, b$position, b$a1, b$a2)
  dup <- duplicated(key) | duplicated(key, fromLast = TRUE)
  j <- match(g$key, key)
  ok <- !is.na(j) & !dup[j]
  if (!any(ok)) return(list(n_match = 0L, d = g[0L]))
  d <- g[which(ok)]
  hit <- b[j[ok]]
  dosage <- gm_dosage(ref, hit$record)
  # PLINK's first allele can be REF or ALT. Align to the signed GWAS beta.
  flip <- hit$a1 != d$effect_allele
  if (any(flip & hit$a2 != d$effect_allele)) stop("Unexpected LD allele")
  dosage[, flip] <- 2 - dosage[, flip, drop = FALSE]
  freq <- colMeans(dosage, na.rm = TRUE) / 2
  missing <- colMeans(is.na(dosage))
  use <- which(is.finite(freq) & freq > cfg$maf & freq < 1 - cfg$maf &
    missing <= cfg$missing & (is.na(d$eaf) | abs(freq - d$eaf) <= cfg$freq_diff))
  if (!length(use)) return(list(n_match = nrow(d), d = d[0L]))
  # Zero after centering is mean imputation. Normalize columns to unit length.
  x <- sweep(dosage[, use, drop = FALSE], 2, 2 * freq[use], "-")
  x[is.na(x)] <- 0
  norms <- sqrt(colSums(x*x))
  keep <- which(norms > 0)
  x <- sweep(x[, keep, drop = FALSE], 2, norms[keep], "/")
  d[["ref_eaf"]] <- freq
  d[["ref_missing"]] <- missing
  d[["ref_flipped"]] <- flip
  list(n_match = nrow(d), d = d[use[keep]], x = x)
}

# Same null-MLE diagnostic as susieR::estimate_s_rss. When SNPs outnumber
# donors, diagonalize X X' and account explicitly for the zero eigenvalues
# of X' X. This avoids a cubic SNP eigendecomposition for every window.
gm_mismatch <- function(z, x, n) {
  if (nrow(x) >= ncol(x)) return(susieR::estimate_s_rss(z, crossprod(x), n = n))
  ev <- eigen(tcrossprod(x), symmetric = TRUE)
  keep <- ev$values >= 1e-8
  lambda <- ev$values[keep]
  z <- z * sqrt((n - 1) / (z^2 + n - 2))
  projections <- drop(crossprod(ev$vectors[, keep, drop = FALSE], x %*% z))
  energy <- projections^2 / lambda
  null_energy <- max(0, sum(z^2) - sum(energy))
  loss <- function(s) {
    v <- (1 - s) * lambda + s
    .5 * (sum(log(v) + energy / v) + (length(z) - length(lambda)) * log(s) + null_energy / s)
  }
  optim(.5, loss, method = "Brent", lower = 0, upper = 1)$par
}

gm_audit <- function(target, trait, cfg) {
  data.frame(gene = target$gene, trait = trait, chromosome = target$chromosome,
    region_id = target$region_id, start = target$start, end = target$end,
    status = "pending", path = NA_character_, detail = NA_character_,
    n_window = 0L, n_common_qc = 0L, n_cohort_qc = 0L, n_ld_match = 0L,
    n_analyzed = 0L, n_reference = NA_integer_, n = NA_real_,
    top_variant = NA_character_, top_abs_z = NA_real_, screen_p = cfg$screen_p,
    coverage = NA_real_, rss_s = NA_real_, n_cs = NA_integer_,
    warnings = NA_character_, stringsAsFactors = FALSE)
}

gm_fit <- function(audit, d, x, cfg, folder) {
  z <- d$beta / d$se
  audit$rss_s <- gm_mismatch(z, x, audit$n)
  if (!is.finite(audit$rss_s) || audit$rss_s > cfg$max_s) {
    audit$status <- "ld_inconsistent"
    return(audit)
  }
  set.seed(cfg$seed)
  warnings <- character()
  fit <- tryCatch(withCallingHandlers(
    susieR::susie_rss(z = z, R = crossprod(x), n = audit$n, L = cfg$L,
      estimate_residual_variance = FALSE, max_iter = cfg$max_iter,
      coverage = .95, min_abs_corr = .5),
    warning = function(w) {
      warnings <<- unique(c(warnings, conditionMessage(w)))
      invokeRestart("muffleWarning")
    }), error = identity)
  if (length(warnings)) audit$warnings <- paste(warnings, collapse = " | ")
  if (inherits(fit, "error")) {
    audit$status <- "rss_failed"
    audit$detail <- conditionMessage(fit)
    return(audit)
  }
  # Retain harmonized input order and fitted components. Never retain donor data.
  metadata <- list(variants = as.data.frame(d), n = audit$n, n_reference = audit$n_reference,
    rss_s = audit$rss_s, trait = audit$trait, region_id = audit$region_id,
    build = "GRCh38", susieR = unname(getNamespaceVersion("susieR")))
  gm_publish(file.path(folder, "gwas_fit.rds"), c(list(fit = fit), metadata))
  components <- fit$sets$cs_index
  audit$n_cs <- length(components)
  if (!isTRUE(fit$converged)) {
    audit$status <- "not_converged"
  } else if (!length(components)) {
    audit$status <- "no_gwas_cs"
  } else {
    if (!is.matrix(fit$lbf_variable) || !identical(dim(fit$alpha), dim(fit$lbf_variable)) ||
        ncol(fit$alpha) != nrow(d) || anyDuplicated(components) || anyNA(components))
      stop("Invalid SuSiE component structure")
    bf <- fit$lbf_variable[components, , drop = FALSE]
    alpha <- fit$alpha[components, , drop = FALSE]
    if (any(!is.finite(bf)) || any(!is.finite(alpha))) stop("Nonfinite GWAS evidence")
    # The fitted uniform SNP prior permits a direct posterior consistency check.
    mass <- exp(bf - apply(bf, 1L, max))
    if (max(abs(mass / rowSums(mass) - alpha)) > 1e-6) stop("Inconsistent GWAS BFs and alpha")
    colnames(bf) <- colnames(alpha) <- d$key
    audit$path <- file.path(folder, "gwas_bfs.rds")
    gm_publish(audit$path, c(list(analysis = "GWAS_SuSiE_RSS", components = components,
                                  lbf = bf, alpha = alpha), metadata))
    audit$status <- "ok"
  }
  audit
}

gm_region <- function(audit, g, b, ref, cfg, folder) {
  audit$n_window <- nrow(g)
  audit$n_reference <- length(ref$ids)
  reject <- function(status) {
    audit$status <- status
    audit
  }
  if (!nrow(g)) return(reject("no_variants"))
  d <- gm_clean(g, audit$chromosome, cfg)
  audit$n_common_qc <- nrow(d)
  if (!nrow(d)) return(reject("no_eligible_snps"))
  z <- abs(d$beta/d$se)
  top <- which.max(z)
  audit$top_variant <- d$key[top]
  audit$top_abs_z <- z[top]
  # The signal threshold admits a whole window, never a subset of its SNPs.
  if (z[top] < qnorm(cfg$screen_p / 2, lower.tail = FALSE)) return(reject("below_screen"))
  if (nrow(d) < cfg$min_snps) return(reject("too_few_snps"))
  ok <- is.finite(d$n) & d$n > 2
  if (!any(ok)) return(reject("missing_n"))
  d <- d[which(ok & d$n >= cfg$min_n_ratio * max(d$n[ok]))]
  audit$n_cohort_qc <- nrow(d)
  if (!audit$top_variant %in% d$key) return(reject("top_missing_after_n_qc"))
  if (nrow(d) < cfg$min_snps) return(reject("too_few_after_n_qc"))
  if (nrow(d) > cfg$max_snps || nrow(d) * as.double(length(ref$ids)) > 1e8)
    return(reject("window_too_large"))
  aligned <- gm_align(d, b, audit$chromosome, ref, cfg)
  audit$n_ld_match <- aligned$n_match
  audit$n_analyzed <- nrow(aligned$d)
  audit$coverage <- audit$n_analyzed / nrow(d)
  if (audit$coverage < cfg$min_coverage || audit$n_analyzed < cfg$min_snps)
    return(reject("low_ld_coverage"))
  d <- aligned$d
  if (!audit$top_variant %in% d$key) return(reject("top_missing_after_ld_qc"))
  audit$n <- median(d$n)
  gm_fit(audit, d, aligned$x, cfg, folder)
}

gm_windows <- function(data, targets) {
  # Positions are sorted once per chromosome. Do not scan the full table per gene.
  first <- findInterval(targets$start - 1, data$position) + 1L
  last <- findInterval(targets$end, data$position)
  function(i) if (first[i] > last[i]) data[0L] else data[seq.int(first[i], last[i])]
}

gm_cached <- function(folder, id, audit, g, b, ref, cfg) {
  receipt <- file.path(folder, "result.rds")
  if (file.exists(receipt)) {
    prev <- readRDS(receipt)
    if (!identical(prev$id, id)) stop("Incompatible inputs or settings. Choose a new run directory")
    if (!identical(tools::md5sum(names(prev$products)), prev$products))
      stop("Cached GWAS products changed. Choose a new run directory")
    return(prev$audit)
  }
  a <- gm_region(audit, g, b, ref, cfg, folder)
  # Keep receipts for expensive, completed fit attempts. Other exclusions
  # are cheap to recompute and need only an audit row.
  if (a$status %in% c("ok","no_gwas_cs","not_converged")) {
    products <- c(file.path(folder, "gwas_fit.rds"), if (a$status == "ok") a$path)
    gm_publish(receipt, list(id = id, audit = a, products = tools::md5sum(products)))
  }
  a
}

gm_worker <- function(root, run, trait, chr, worker = 1L, workers = 1L, cfg = gm_config()) {
  root <- normalizePath(root, winslash = "/", mustWork = TRUE)
  run <- normalizePath(run, winslash = "/", mustWork = TRUE)
  chr <- as.character(chr)
  stopifnot(chr %in% as.character(1:22), grepl("^[A-Za-z0-9_]+$", trait),
            worker >= 1L, worker <= workers)
  data.table::setDTthreads(1L)
  if (!requireNamespace("susieR", quietly = TRUE)) stop("Install susieR for GWAS SuSiE RSS")
  targets_path <- file.path(run, "targets.csv")
  targets <- data.table::fread(file = targets_path, data.table = FALSE,
    colClasses = list(character = c("gene","chromosome","region_id")), na.strings = "")
  stopifnot(all(c("gene","chromosome","region_id","start","end") %in% names(targets)),
            nrow(targets) > 0, !anyNA(targets[c("gene","chromosome","region_id","start","end")]),
            !anyDuplicated(targets$region_id), all(grepl("^[A-Za-z0-9_]+$", targets$region_id)),
            all(targets$start >= 1 & targets$end >= targets$start))
  targets$chromosome <- gm_chrom(targets$chromosome)
  targets <- targets[targets$chromosome == chr, , drop = FALSE]
  targets <- targets[(seq_len(nrow(targets))-1L) %% workers == worker-1L, , drop = FALSE]
  output <- file.path(run, "audit", trait, sprintf("chr%s_worker%d.csv", chr, worker))
  if (!nrow(targets)) {
    gm_publish(output, gm_audit(targets[NA_integer_, ], trait, cfg)[0, ], csv = TRUE)
    return(invisible(NULL))
  }
  stats <- file.path(root, "derived/gwas", trait, paste0("chr", chr, ".tsv"))
  bfile <- Sys.getenv("GWAS_LD_BFILE", "")
  external <- nzchar(bfile)
  bfile <- if (external) gsub("{chr}", chr, bfile, fixed = TRUE) else
    file.path(root, "derived/ld", paste0("chr", chr))
  keep <- Sys.getenv("GWAS_LD_KEEP", "")
  files <- c(stats, file.path(dirname(stats), "READY"), paste0(bfile, c(".bim",".bed",".fam")),
             if (!external) paste0(bfile, ".READY"), if (nzchar(keep)) keep, targets_path)
  signature <- list(schema = 1L, sources = gm_stamp(files), config = cfg,
    susieR = unname(getNamespaceVersion("susieR")), trait = trait, chr = chr)
  data <- gm_gwas(stats, chr)
  ref <- gm_reference(bfile, keep, chr, cfg)
  stats_for <- gm_windows(data, targets)
  markers_for <- gm_windows(ref$bim, targets)
  rows <- vector("list", nrow(targets))
  for (i in seq_len(nrow(targets))) {
    a <- gm_audit(targets[i, ], trait, cfg)
    folder <- file.path(run, "fits", trait, a$region_id)
    id <- c(signature, list(gene = a$gene, region_id = a$region_id, start = a$start, end = a$end))
    rows[[i]] <- tryCatch(gm_cached(folder, id, a, stats_for(i), markers_for(i), ref, cfg),
      error = function(e) {
        a$status <- "error"
        a$detail <- conditionMessage(e)
        message("Failed ", a$gene, " ", a$detail)
        a
      })
    if (i %% 100L == 0L) message("Completed ", i, "/", nrow(targets), " windows")
  }
  if (!identical(signature$sources, gm_stamp(files))) stop("Worker inputs changed during execution")
  audit <- data.table::rbindlist(rows)
  gm_publish(output, audit, csv = TRUE)
  print(table(audit$status))
  if ("error" %in% audit$status) stop("Failed windows. Inspect ", output)
  invisible(audit)
}

if (sys.nframe() == 0L) {
  args <- commandArgs(trailingOnly = TRUE)
  if (!length(args) %in% c(4L,6L)) stop("Usage: finemap_gwas.R ROOT RUN TRAIT CHR [worker workers]")
  if (length(args) == 4L) args <- c(args, "1", "1")
  gm_worker(args[1], args[2], args[3], args[4], as.integer(args[5]), as.integer(args[6]))
}
