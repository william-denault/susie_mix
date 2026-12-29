# Binary annotations used by the existing Slider enrichment analysis.
mix18_bed_spec <- function(pointer = file.path(
    "slider_fit_npmle_unimod/summaries/followup/enrichment", "latest_verified.txt")) {
  path <- trimws(readLines(pointer, warn = FALSE))
  if (length(path) != 1 || !nzchar(path)) stop("Invalid verified enrichment pointer.")
  manifest <- file.path(path, "annotations.csv")
  a <- read.csv(manifest, stringsAsFactors = FALSE)
  tracks <- c("segmental_duplication", "dnase_cluster_pooled", "phastcons_100way_element")
  ids <- match(tracks, a$annotation)
  stopifnot(all(c("format","tissue","missing","build") %in% names(a)), !anyNA(ids),
            !anyDuplicated(a$annotation), all(a$format[ids] == "bed"),
            all(a$tissue[ids] == "*"), all(a$missing[ids] == "zero"),
            all(a$build[ids] == "GRCh38"))
  files <- sapply(1:22, function(chr) file.path(path, "tracks", chr, paste0(ids, ".rds")))
  dimnames(files) <- list(tracks, as.character(1:22))
  if (!all(file.exists(files))) stop("Incomplete pooled BED cache in ", path)
  list(files = files, sources = c(pointer, manifest, files))
}

mix18_interval <- function(path) {
  z <- readRDS(path)
  if (is.null(z)) return(function(at) rep(FALSE, length(at)))
  stopifnot(is.numeric(z$start), is.numeric(z$end), length(z$start) == length(z$end),
            !is.unsorted(z$start), all(z$start >= 0 & z$end > z$start), is.null(z$value))
  if (!length(z$start)) return(function(at) rep(FALSE, length(at)))
  # Cumulative ends account for nested intervals. A sparse index avoids
  # scanning an entire chromosome for sortedness on every R 4.2 lookup.
  ends <- cummax(z$end)
  step <- 1e6
  offsets <- findInterval(seq(0, max(z$start) + step, by = step), z$start)
  function(at) {
    lim <- pmin(floor(range(at)/step) + 1:2, length(offsets))
    first <- max(1L, offsets[lim[1]])
    last <- offsets[lim[2]]
    if (!last) return(rep(FALSE, length(at)))
    i <- findInterval(at, z$start[first:last])
    i > 0L & at < ends[first - 1L + pmax(i, 1L)]
  }
}

mix18_bed_reader <- function(spec) {
  cache <- new.env(parent = emptyenv())
  function(snps) {
    id <- sub("^chr", "", snps, ignore.case = TRUE)
    if (any(!grepl("^([0-9]+|X|Y|M|MT)[:_][1-9][0-9]*([:_]|$)", id)) ||
        any(grepl("_b[0-9]+", id) & !grepl("_b38(_|$)", id)))
      stop("Invalid GRCh38 SNP identifiers.")
    chr <- sub("[:_].*$", "", id)
    at <- as.numeric(sub("[:_].*$", "", sub("^[^:_]+[:_]", "", id))) - 1
    values <- matrix(NA, length(snps), nrow(spec$files),
                     dimnames = list(snps, rownames(spec$files)))
    for (ch in intersect(unique(chr), colnames(spec$files))) {
      if (is.null(cache[[ch]])) cache[[ch]] <- lapply(spec$files[, ch], mix18_interval)
      j <- which(chr == ch)
      for (k in seq_along(cache[[ch]])) values[j, k] <- cache[[ch]][[k]](at[j])
    }
    values
  }
}

mix18_bins <- function(mix, ref, annotations) {
  stopifnot(identical(names(mix$pip), names(ref$pip)))
  x <- annotations[names(mix$pip), , drop = FALSE]
  edges <- c(0, .001, .01, .1, .5, .9, 1)
  b <- length(edges)
  bins <- c(findInterval(mix$pip, edges), b + findInterval(ref$pip, edges))
  tested <- tabulate(bins, 2L*b)
  stats <- lapply(seq_len(ncol(x)), function(i) {
    v <- x[, i]
    cbind(measured = if (anyNA(v)) tabulate(bins[rep(!is.na(v), 2)], 2L*b) else tested,
          hits = tabulate(bins[rep(!is.na(v) & v == 1, 2)], 2L*b))
  })
  out <- data.frame(annotation = rep(colnames(x), each = 2L*b),
                    model = rep(c("mix","additive"), each = b), lower = edges,
                    upper = c(edges[-1], 1), tested = tested, do.call(rbind, stats))
  # Store only occupied bins per gene and tissue. Restore blanks when pooling.
  out[out$tested > 0L, ]
}
