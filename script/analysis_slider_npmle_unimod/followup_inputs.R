# Inputs are GRCh38. Only a declared exhaustive track may use zero for an absent site.
fu_read <- function(path, required, ...) {
  d <- data.table::fread(file = path, ..., data.table = FALSE, showProgress = FALSE,
                        na.strings = c("", "NA"))
  if (!nrow(d) || !all(required %in% names(d)))
    stop("Expected nonempty ", path, " with ", paste(required, collapse = ", "))
  d
}

fu_manifest <- function(input, kind, genes, tissues, filename = paste0(kind, ".csv")) {
  path <- file.path(input, filename)
  ann <- kind == "annotations"
  cols <- c("format", "path", "build", if (ann) c("annotation", "tissue", "missing") else c("gene", "trait"))
  d <- fu_read(path, cols, colClasses = "character")
  if (anyNA(d[cols]) || any(d$build != "GRCh38") || any(!nzchar(trimws(unlist(d[cols])))))
    stop("Missing fields or wrong genome build in ", path)
  d$path <- vapply(d$path, function(p) normalizePath(sem_path(p, input), winslash = "/", mustWork = TRUE), "")
  if (ann) {
    if (!all(d$format %in% c("bed", "bedgraph", "variants")) ||
        !all(d$missing %in% c("unknown", "zero")) || !all(d$tissue %in% c("*", tissues)) ||
        anyDuplicated(d[c("annotation", "tissue")]) ||
        any(d$annotation[d$tissue == "*"] %in% d$annotation[d$tissue != "*"]))
      stop("Invalid annotation format, missing policy, tissue, duplicate or conflicting track in ", path)
  } else {
    if (anyDuplicated(d[c("gene","trait")]) || !all(d$gene %in% genes) ||
        !all(d$format %in% c("long", "em_susie", "susie_rss")))
      stop("Need one GWAS source per known gene and trait (long, susie_rss or em_susie)")
  }
  d
}

fu_track <- function(row) {
  if (row$format == "variants") {
    x <- fu_read(row$path, c("snp", "value"), colClasses = c(snp = "character"))
    x$snp <- ff_snp_id(x$snp)
    x$chr <- sem_coordinates(x$snp)$chromosome
    if ("gene" %in% names(x)) {
      if (anyNA(x$gene)) stop("Missing annotation gene: ", row$path)
      x$key <- paste(x$gene, x$snp, sep = "|")
    } else x$key <- x$snp
    if (anyDuplicated(x$key) || !is.numeric(x$value) || any(is.infinite(x$value)))
      stop("Duplicate variant key or invalid score: ", row$path)
    return(split(x[intersect(c("gene","key","value"), names(x))], x$chr))
  }
  # BED uses a zero-based start and an exclusive end, unlike the one-based SNP IDs.
  n <- if (row$format == "bed") 3L else 4L
  x <- fu_read(row$path, character(), header = FALSE, sep = "\t", select = seq_len(n))
  names(x) <- c("chr","start","end","value")[seq_len(n)]
  x$chr <- sub("^chr", "", x$chr, ignore.case = TRUE)
  if (anyNA(x) || !is.numeric(x$start) || !is.numeric(x$end) ||
      any(!is.finite(x$end) | x$start < 0 | x$end <= x$start |
          x$start != floor(x$start) | x$end != floor(x$end)) ||
      (n == 4L && (!is.numeric(x$value) || any(!is.finite(x$value)))))
    stop("Invalid BED coordinates or scores in ", row$path)
  x <- x[order(x$chr, x$start), , drop = FALSE]
  lapply(split(x, x$chr), function(z) {
    if (n == 3L) {
      # Cumulative maxima handle nested and partially overlapping peaks.
      list(start = z$start, end = cummax(z$end))
    } else {
      if (any(head(z$end, -1L) > tail(z$start, -1L))) stop("Overlapping bedGraph intervals: ", row$path)
      list(start = z$start, end = z$end, value = z$value)
    }
  })
}

fu_index_tracks <- function(rows, cache, chromosomes) {
  for (j in seq_len(nrow(rows))) {
    message("Indexing ", rows$annotation[j], " / ", rows$tissue[j])
    by_chr <- fu_track(rows[j, ])
    if (!length(intersect(names(by_chr), chromosomes))) stop("No matching chromosomes: ", rows$path[j])
    for (chr in chromosomes)
      sem_save(by_chr[[chr]], file.path(cache, chr, paste0(j, ".rds")))
  }
}

fu_tracks <- function(rows, cache, chr) {
  lapply(seq_len(nrow(rows)), function(j) {
    data <- readRDS(file.path(cache, chr, paste0(j, ".rds")))
    if (is.data.frame(data)) {
      data <- data.table::as.data.table(data)
      data.table::setkeyv(data, "key")
    }
    list(data = data, name = rows$annotation[j], tissue = rows$tissue[j],
         absent = if (rows$missing[j] == "zero") 0 else NA_real_)
  })
}

fu_annotate <- function(region, tracks, chr) {
  if (!length(tracks) || !length(region$snps)) return(list())
  pos <- sem_coordinates(region$snps)
  if (anyNA(pos) || any(pos$chromosome != chr)) stop("Fit SNP outside gene chromosome: ", region$gene)
  at <- pos$position - 1
  out <- list()
  for (track in tracks) {
    if (!track$tissue %in% c("*", region$tissue)) next
    x <- track$data
    scores <- rep(track$absent, length(at))
    if (is.data.frame(x)) {
      keys <- if ("gene" %in% names(x)) paste(region$gene, region$snps, sep = "|") else region$snps
      j <- x[list(keys), which = TRUE]
      hits <- !is.na(j)
      scores[hits] <- x$value[j[hits]]
    } else if (!is.null(x)) {
      j <- findInterval(at, x$start)
      hits <- j > 0L & at < x$end[pmax(j, 1L)]
      scores[hits] <- if (is.null(x$value)) 1 else x$value[j[hits]]
    }
    out[[track$name]] <- scores
  }
  out
}

# EM follow-up saved unordered non-palindromic allele keys. Keep the full
# GWAS denominator including SNPs absent from the QTL fits.
fu_gwas_rds <- function(path) {
  g <- readRDS(path)
  if (!identical(g$analysis, "GWAS_SuSiE_RSS") || !is.matrix(g$lbf) ||
      !nrow(g$lbf) || length(g$components) != nrow(g$lbf) || anyDuplicated(g$components) ||
      is.null(colnames(g$lbf)) || anyDuplicated(colnames(g$lbf)))
    stop("Expected saved GWAS SuSiE component BFs: ", path)
  keys <- colnames(g$lbf)
  if (any(!grepl("^[0-9]+:[1-9][0-9]*:[ACGT]:[ACGT]$", keys)))
    stop("Bad unordered GRCh38 keys in ", path)
  a <- data.table::tstrsplit(keys, ":", fixed = TRUE)
  if (any(a[[3]] >= a[[4]] | paste0(a[[3]], a[[4]]) %in% c("AT","CG")))
    stop("Unsorted, identical or ambiguous alleles in ", path)
  snp <- function(x, y) paste0("chr", a[[1]], "_", a[[2]], "_", x, "_", y, "_b38")
  data.frame(signal = rep(as.character(g$components), each = ncol(g$lbf)),
             snp = snp(a[[3]], a[[4]]), snp_reverse = snp(a[[4]], a[[3]]),
             lbf = as.vector(t(g$lbf)))
}

fu_gwas <- function(rows, chr) {
  if (!nrow(rows)) return(NULL)
  pieces <- lapply(seq_len(nrow(rows)), function(i) {
    row <- rows[i, ]
    if (row$format == "long") {
      z <- fu_read(row$path, c("signal","snp","lbf"), colClasses = c(signal = "character"))
      for (col in intersect(c("trait", "gene"), names(z)))
        if (anyNA(z[[col]]) || any(z[[col]] != row[[col]])) stop("GWAS ", col, " mismatch in ", row$path)
      z <- z[c("signal","snp","lbf")]
      z$snp <- ff_snp_id(z$snp)
      z$snp_reverse <- NA_character_
      sets <- split(z$snp, z$signal)
      if (!length(sets) || !all(vapply(sets, setequal, logical(1), sets[[1L]])))
        stop("GWAS signals must cover the full same SNP set: ", row$path)
    } else z <- fu_gwas_rds(row$path)
    if (any(sem_coordinates(z$snp)$chromosome != chr)) stop("Wrong GWAS chromosome: ", row$path)
    z$trait <- row$trait
    z$gene <- row$gene
    z
  })
  fc_prepare_gwas(data.table::rbindlist(pieces, use.names = TRUE))
}
