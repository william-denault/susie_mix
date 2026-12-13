# Descriptive CS agreement on exact biological SNP IDs. Zero-CS fitted regions
# remain in the denominator; unavailable/QC-skipped fits are not zero-CS fits.
sem_agreement_annotations <- function(s) {
  if (!is.null(s$agreement_annotations)) return(s$agreement_annotations)
  path <- s$agreement_annotation_file
  if (is.null(path)) path <- file.path(s$datadir, "Homo_sapiens.GRCh38.103.chr.reformatted.collapse_only.gene.gtf.gz")
  if (!file.exists(path)) {
    warning("Gene annotation missing: ", path, ". Counts/overlaps will run; TSS distances will be unavailable.")
    return(data.frame())
  }
  if (grepl("[.]csv$", path, ignore.case = TRUE)) return(read.csv(path, stringsAsFactors = FALSE))
  if (!requireNamespace("data.table", quietly = TRUE)) stop("data.table is needed for the gene GTF.")
  suppressPackageStartupMessages(library(data.table))
  env <- new.env(parent = globalenv())
  source(file.path(s$project_dir, "script/analysis_slider_npmle_unimod_reuse100_20261206/support/get_gene_annotations.R"), local = env)
  env$get_gene_annotations(path)
}
sem_agreement_tss <- function(gene, s, annotations) {
  blank <- list(chromosome = NA_character_, tss = NA_real_, strand = NA_character_, status = "missing_annotation")
  if (!nrow(annotations)) return(blank)
  required <- c("gene_name", "chromosome", "start", "end", "strand")
  if (!all(required %in% names(annotations))) stop("Annotation must contain: ", paste(required, collapse = ", "))
  idx <- which(annotations$gene_name == gene)
  if (!is.null(s$gene_index) && "expression_id" %in% names(s$gene_index) && "ensembl" %in% names(annotations)) {
    id <- s$gene_index$expression_id[match(gene, s$gene_index$gene)]
    if (length(id) == 1L && !is.na(id) && nzchar(id)) idx <- which(sub("\\..*$", "", annotations$ensembl) == sub("\\..*$", "", id))
  }
  if (!length(idx)) return(blank)
  a <- annotations[idx, , drop = FALSE]
  a$chromosome <- toupper(sub("^chr", "", a$chromosome, ignore.case = TRUE))
  a$tss <- ifelse(a$strand == "+", a$start, ifelse(a$strand == "-", a$end, NA_real_))
  z <- unique(a[c("chromosome", "tss", "strand")])
  if (nrow(z) != 1L) { blank$status <- "ambiguous_annotation"; return(blank) }
  if (!is.finite(z$tss) || is.na(z$chromosome) || !z$strand %in% c("+", "-")) { blank$status <- "invalid_annotation"; return(blank) }
  list(chromosome = z$chromosome, tss = as.numeric(z$tss), strand = z$strand, status = "ok")
}
sem_tss_distance <- function(snp, annotation) {
  out <- list(signed_bp = NA_real_, absolute_bp = NA_real_, status = annotation$status)
  if (annotation$status != "ok") return(out)
  pos <- sem_coordinates(snp)
  if (nrow(pos) != 1L || anyNA(pos)) { out$status <- "unparsed_snp"; return(out) }
  if (pos$chromosome != annotation$chromosome) { out$status <- "chromosome_mismatch"; return(out) }
  out$signed_bp <- (pos$position - annotation$tss) * if (annotation$strand == "+") 1 else -1
  out$absolute_bp <- abs(out$signed_bp); out
}

# Hungarian assignment, square maximum-weight matrix. Zero-weight assignments
# are removed by the caller. This avoids greedy reuse of the same CS.
sem_maximum_assignment <- function(weights) {
  nr <- nrow(weights); nc <- ncol(weights)
  if (!nr || !nc) return(matrix(integer(), ncol = 2L))
  n <- max(nr, nc); w <- matrix(0, n, n); w[seq_len(nr), seq_len(nc)] <- weights
  cost <- max(w) - w; u <- v <- numeric(n + 1L); p <- way <- integer(n + 1L)
  for (i in seq_len(n)) {
    p[1L] <- i; j0 <- 1L; minv <- rep(Inf, n + 1L); used <- rep(FALSE, n + 1L)
    repeat {
      used[j0] <- TRUE; i0 <- p[j0]; delta <- Inf; j1 <- 0L
      for (j in 2:(n + 1L)) if (!used[j]) {
        cur <- cost[i0, j - 1L] - u[i0 + 1L] - v[j]
        if (cur < minv[j]) { minv[j] <- cur; way[j] <- j0 }
        if (minv[j] < delta) { delta <- minv[j]; j1 <- j }
      }
      for (j in seq_len(n + 1L)) {
        if (used[j]) { u[p[j] + 1L] <- u[p[j] + 1L] + delta; v[j] <- v[j] - delta }
        else minv[j] <- minv[j] - delta
      }
      j0 <- j1
      if (p[j0] == 0L) break
    }
    repeat { j1 <- way[j0]; p[j0] <- p[j1]; j0 <- j1; if (j0 == 1L) break }
  }
  ans <- cbind(p[-1L], seq_len(n))
  ans <- ans[ans[, 1] <= nr & ans[, 2] <= nc, , drop = FALSE]
  ans[weights[ans] > 0, , drop = FALSE]
}
sem_cs_overlaps <- function(a, b) {
  na <- nrow(a); nb <- nrow(b)
  rows <- list(); adjacency <- matrix(FALSE, na, nb); jaccard <- matrix(0, na, nb)
  if (na && nb) for (i in seq_len(na)) for (j in seq_len(nb)) {
    aa <- strsplit(a$members[i], ";", fixed = TRUE)[[1]]
    bb <- strsplit(b$members[j], ";", fixed = TRUE)[[1]]
    overlap <- length(intersect(aa, bb)); un <- length(union(aa, bb))
    adjacency[i, j] <- overlap > 0; jaccard[i, j] <- overlap / un
    rows[[length(rows) + 1L]] <- data.frame(add_index = i, slider_index = j,
      additive_cs = a$cs[i], slider_cs = b$cs[j], n_intersection = overlap, n_union = un,
      jaccard = overlap / un, overlap_coefficient = overlap / min(length(aa), length(bb)),
      fraction_additive = overlap / length(aa), fraction_slider = overlap / length(bb),
      additive_size = length(aa), slider_size = length(bb),
      additive_purity = a$purity[i], slider_purity = b$purity[j],
      exact_cs = setequal(aa, bb), same_lead = a$lead_snp[i] == b$lead_snp[j],
      additive_lead_in_slider = a$lead_snp[i] %in% bb, slider_lead_in_additive = b$lead_snp[j] %in% aa,
      lead_distance_bp = sem_distance(a$lead_snp[i], b$lead_snp[j]))
  }
  pairs <- sem_bind(rows)
  # First maximize matched CS count, then total Jaccard among those matchings.
  selected <- sem_maximum_assignment(adjacency * (min(na, nb) + 1 + jaccard))
  matches <- data.frame()
  if (nrow(pairs)) {
    keys <- paste(pairs$add_index, pairs$slider_index)
    pairs$matched <- keys %in% if (nrow(selected)) paste(selected[, 1], selected[, 2]) else character()
    matches <- pairs[pairs$matched, , drop = FALSE]
  }
  list(pairs = pairs, matches = matches, additive_degree = rowSums(adjacency), slider_degree = colSums(adjacency))
}

sem_agreement_gene <- function(task, s) {
  gene <- task$gene; annotation <- task$signature$upstream$annotation
  z <- sem_get_model_comparison(s, gene, refresh = !isTRUE(s$resume))
  rows <- cs_rows <- pairs <- matches <- errors <- list()
  if (length(z$errors)) errors[[1L]] <- data.frame(gene = gene, tissue = NA_character_, message = paste(z$errors, collapse = "; "))
  for (tissue in names(z$tissues)) {
    ans <- tryCatch({
      e <- z$tissues[[tissue]]; a <- e$additive; b <- e$slider
      eligible <- a$status == "ok" && b$status == "ok" && e$sample_check != "mismatch"
      row <- data.frame(gene = gene, tissue = tissue, additive_status = a$status, slider_status = b$status,
        status = if (eligible) "comparable" else if (e$sample_check == "mismatch") "sample_mismatch" else "fit_unavailable",
        sample_check = e$sample_check, n_cs_additive = a$n_cs, n_cs_slider = b$n_cs,
        n_additive = if (length(a$n)) a$n else NA_integer_, n_slider = if (length(b$n)) b$n else NA_integer_,
        additive_converged = if (length(a$converged)) a$converged else NA, slider_converged = if (length(b$converged)) b$converged else NA,
        n_snps_additive = if (length(a$n_snps)) a$n_snps else NA_integer_, n_snps_slider = if (length(b$n_snps)) b$n_snps else NA_integer_,
        n_common_snps = e$n_common_snps, pip_correlation = e$pip_correlation,
        likelihood_difference = e$likelihood_difference, tss = annotation$tss, strand = annotation$strand,
        annotation_status = annotation$status)
      row$different_lead <- NA; row$tss_pair_available <- FALSE
      for (model in c("additive", "slider")) {
        f <- e[[model]]
        if (f$status == "ok" && nrow(f$cs)) {
          cs <- f$cs; cs$gene <- gene; cs$tissue <- tissue; cs$model <- model
          cs$converged <- f$converged
          cs_rows[[length(cs_rows) + 1L]] <- cs
        }
        if (length(f$message)) errors[[length(errors) + 1L]] <- data.frame(gene = gene, tissue = tissue, message = paste(model, f$message))
      }
      if (eligible) {
        row$cs_difference <- b$n_cs - a$n_cs
        row$count_relation <- if (row$cs_difference > 0) "slider_more" else if (row$cs_difference < 0) "slider_fewer" else "equal"
        row$count_pattern <- paste(a$n_cs, b$n_cs, sep = "_vs_")
        row$complex_imbalance <- (a$n_cs >= 3 && b$n_cs == 1) || (b$n_cs >= 3 && a$n_cs == 1)
        ov <- sem_cs_overlaps(a$cs, b$cs)
        row$n_matched_cs <- nrow(ov$matches)
        row$n_additive_unmatched <- a$n_cs - nrow(ov$matches); row$n_slider_unmatched <- b$n_cs - nrow(ov$matches)
        row$n_additive_with_overlap <- sum(ov$additive_degree > 0); row$n_slider_with_overlap <- sum(ov$slider_degree > 0)
        row$n_additive_to_multiple_slider <- sum(ov$additive_degree > 1)
        row$n_slider_to_multiple_additive <- sum(ov$slider_degree > 1)
        row$n_exact_matched_cs <- sum(ov$matches$exact_cs); row$n_same_lead_matches <- sum(ov$matches$same_lead)
        row$mean_matched_jaccard <- if (nrow(ov$matches)) mean(ov$matches$jaccard) else NA_real_
        for (field in c("pairs", "matches")) if (nrow(ov[[field]])) {
          d <- ov[[field]]; d$gene <- gene; d$tissue <- tissue
          if (field == "pairs") pairs[[length(pairs) + 1L]] <- d else matches[[length(matches) + 1L]] <- d
        }
        if (a$n_cs == 1L && b$n_cs == 1L) {
          row$additive_lead_snp <- a$cs$lead_snp; row$slider_lead_snp <- b$cs$lead_snp
          row$different_lead <- row$additive_lead_snp != row$slider_lead_snp
          row$lead_distance_bp <- sem_distance(row$additive_lead_snp, row$slider_lead_snp)
          da <- sem_tss_distance(row$additive_lead_snp, annotation); db <- sem_tss_distance(row$slider_lead_snp, annotation)
          row$additive_tss_signed_bp <- da$signed_bp; row$slider_tss_signed_bp <- db$signed_bp
          row$additive_tss_absolute_bp <- da$absolute_bp; row$slider_tss_absolute_bp <- db$absolute_bp
          row$additive_tss_status <- da$status; row$slider_tss_status <- db$status
          row$tss_pair_available <- da$status == "ok" && db$status == "ok"
        }
      }
      row
    }, error = identity)
    if (inherits(ans, "error")) errors[[length(errors) + 1L]] <- sem_error(gene, tissue, ans)
    else rows[[length(rows) + 1L]] <- ans
  }
  list(results = sem_bind(rows), cs = sem_bind(cs_rows), overlap_pairs = sem_bind(pairs), matches = sem_bind(matches), errors = sem_bind(errors))
}
sem_summarize_agreement <- function(s) {
  delta <- sem_load_summary(s, "delta_summary"); sem_assert_snapshot(delta$metadata, s)
  annotations <- sem_agreement_annotations(s)
  # Included fitted genes, including those with no reported slider CS. This
  # deliberately differs from 03's smaller case-selection gene list.
  fa <- delta$files
  fa <- fa[fa$status == "included", , drop = FALSE]
  if (anyDuplicated(fa$gene)) stop("Duplicate included genes in delta file audit.")
  tasks <- lapply(seq_len(nrow(fa)), function(i) sem_task(file.path(s$results_dir, fa$file[i]), fa$gene[i],
    upstream = list(annotation = sem_agreement_tss(fa$gene[i], s, annotations)),
    baseline = file.path(s$baseline_dir, paste0(fa$gene[i], ".rds"))))
  metadata <- list(settings = s, source_summary = delta$metadata,
    matching = "Maximum-cardinality positive SNP-overlap matching, then maximum total Jaccard; one-to-one",
    likelihood = "2 * [(final ELBO + sum KL)_slider - (final ELBO + sum KL)_additive]; descriptive")
  sem_run_stage(s, "agreement", tasks, metadata, sem_agreement_gene)
}
