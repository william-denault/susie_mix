#!/usr/bin/env Rscript
# Posterior delta sensitivity to lead-SNP selection, from saved RCC fits.
# Rscript --vanilla plot_slider_selection.R /project2/mstephens/wdenault/susie_mix
# Or source this file, then call run_slider_selection(project). No fitting packages needed.
# The optional Slurm wrapper splits the same calculation into prepare/extract/plot.

run_slider_selection <- local({
methods <- c("npmle", "unimodal")
labels <- c(npmle = "NPMLE", unimodal = "Unimodal")
purity_cut <- 0.5    # must match the saved cross-tissue seed definition
lfsr_cut <- 0.05     # colours only
pip_cut <- 0.5       # supplementary panels only
variance_cut <- 1e-9 # exclude inactive components for the outside-CS extension
chunk_size <- 100L   # genes per restart file, across both priors

stamp_files <- function(paths) {
  info <- file.info(paths)
  if (anyNA(info$size)) stop("Missing input: ", paths[which(is.na(info$size))[1]])
  data.frame(path = paths, size = info$size, modified = as.numeric(info$mtime),
             row.names = NULL, stringsAsFactors = FALSE)
}

key <- function(gene, snp) paste(gene, snp, sep = "\r")
load_plan <- function(home, inputs) {
  saved <- lapply(methods, function(m) {
    x <- readRDS(file.path(home, "summaries", m, "cross_tissue_summary.rds"))
    s <- x$metadata$settings
    if (!isTRUE(x$metadata$progress$complete) || !isTRUE(s$high_purity == purity_cut) ||
        !identical(s$iteration, "iteration_001") ||
        !identical(s$results_root, file.path(home, "current", m)))
      stop("Unexpected path, selection or incomplete cross-tissue input for ", m)
    if (is.null(s$gene_index) || !nrow(x$seeds)) stop("Missing index or leads for ", m)
    if (!identical(s$results_dir, file.path(s$results_root, s$iteration, "results")) ||
        !isTRUE(x$metadata$source_summary$progress$complete))
      stop("Unexpected saved fit path or incomplete source summary for ", m)
    if (any(!is.finite(x$seeds$purity) | x$seeds$purity < purity_cut))
      stop("Inconsistent saved CS purity in ", m)
    x
  })
  names(saved) <- methods
  tissues <- sort(unique(as.character(saved[[1]]$metadata$tissues)))
  if (length(tissues) < 2L || !setequal(tissues, saved[[2]]$metadata$tissues))
    stop("Expected the same two or more tissues in the two saved summaries.")
  # Use the same (gene, SNP) row numbers for both priors. Repeated leads collapse.
  keys <- unique(do.call(rbind, lapply(saved, function(x)
    data.frame(gene = x$seeds$gene, snp = x$seeds$lead_snp, stringsAsFactors = FALSE))))
  keys <- keys[order(keys$gene, keys$snp), , drop = FALSE]
  rownames(keys) <- NULL
  if (anyNA(keys)) stop("Missing lead identifiers.")
  ids <- key(keys$gene, keys$snp)
  n <- nrow(keys)
  locate <- function(gene, snp, tissue) {
    idx <- match(key(gene, snp), ids) + n * (match(tissue, tissues) - 1L)
    if (anyNA(idx)) stop("Unexpected gene, SNP or tissue in the cross-tissue summary.")
    idx
  }
  lead <- lapply(saved, function(x) {
    flag <- logical(n * length(tissues))
    a <- x$seeds
    flag[locate(a$gene, a$lead_snp, a$tissue)] <- TRUE
    flag
  })
  union_lead <- lead[[1]] | lead[[2]]
  datasets <- list()
  for (m in methods) {
    x <- saved[[m]]
    r <- x$results
    snap <- x$metadata$source_summary$files
    gi <- x$metadata$settings$gene_index
    idx <- locate(r$gene, r$snp, r$tissue)
    if (anyDuplicated(idx)) stop("Duplicate gene/SNP/tissue rows in ", m)
    z <- data.frame(lead = lead[[m]], status = "unused", delta = NA_real_,
                    lfsr = NA_real_, pip = NA_real_, stringsAsFactors = FALSE)
    z$status[union_lead] <- "other_method_lead"
    z$status[idx] <- as.character(r$status)
    z$delta[idx] <- r$delta_mean
    z$lfsr[idx] <- r$lfsr
    z$pip[idx] <- r$pip
    if (any(z$lead & z$status == "other_method_lead"))
      stop("A saved lead has no matching tissue record in ", m)
    # A lead found only by the other prior may refer to a gene without a
    # readable fit in this prior's frozen input list. Do not use a newer fit.
    extra <- which(z$status == "other_method_lead")
    available <- gi$gene[gi$file %in% snap$file]
    z$status[extra[!keys$gene[(extra - 1L) %% n + 1L] %in% available]] <- "fit_unavailable"
    datasets[[m]] <- list(data = z, settings = x$metadata$settings,
                          snapshot = snap,
                          scanned = x$metadata$source_summary$progress$total,
                          seed_genes = length(unique(x$seeds$gene)),
                          errors = NROW(x$errors))
  }
  # In the original summaries SNPs outside reported sets have NA delta, even if
  # the fit contains their joint probabilities. Request only the missing cells.
  requested <- lapply(datasets, function(d) {
    rows <- which(d$data$status %in% c("not_in_reported_cs", "other_method_lead"))
    data.frame(row = rows, keys[(rows - 1L) %% n + 1L, , drop = FALSE],
               tissue = tissues[(rows - 1L) %/% n + 1L], row.names = NULL)
  })
  genes <- sort(unique(c(requested[[1]]$gene, requested[[2]]$gene)))
  groups <- split(genes, ceiling(seq_along(genes) / chunk_size))
  list(schema = 1L, inputs = inputs, tissues = tissues, keys = keys, datasets = datasets,
       requested = requested, groups = groups, variance_cut = variance_cut)
}

# Preserve saved in-CS estimates. For extra SNPs from the other prior, use the
# original rule: highest-alpha containing CS. Only when no CS contains the SNP,
# use the active single effect with highest SNP alpha (first component on ties).
# Normalize that component's joint probabilities, conditional on this SNP.
extract_tissue <- function(x, snps) {
  z <- data.frame(status = rep("tissue_missing", length(snps)), delta = NA_real_,
                  lfsr = NA_real_, pip = NA_real_, stringsAsFactors = FALSE)
  if (is.null(x)) return(z)
  f <- x$fit_slide_prior
  if (is.null(f)) {
    z$status <- if (identical(x$status, "fit_error")) "fit_error" else "tissue_skipped"
    return(z)
  }
  ids <- sem_snps(f, x$predictor_map)
  grid <- f$delta_grid
  L <- nrow(f$alpha)
  if (!identical(dim(f$alpha_delta), c(dim(f$alpha), length(grid))) ||
      !length(grid) || !all(is.finite(grid)) || !any(grid == 0) || any(abs(grid) > 1) ||
      !length(f$V) || !length(f$V) %in% c(1L, L) || any(!is.finite(f$V) | f$V < 0) ||
      !is.logical(f$delta_forced) || length(f$delta_forced) != length(ids) || anyNA(f$delta_forced))
    stop("Missing or inconsistent saved alpha_delta, V or delta_forced.")
  active <- which(rep_len(f$V, L) > variance_cut)
  j <- match(snps, ids)
  z$status <- "snp_absent_after_qc"
  z$pip <- sem_pip(f)[j]
  cs <- sem_cs(f)
  assignment <- sem_selected_cs(f, j)
  for (k in which(!is.na(j))) {
    snp <- j[k]
    if (f$delta_forced[snp]) {
      z$status[k] <- "forced_delta_zero"
      next
    }
    member <- !is.na(assignment[k])
    if (member) {
      ell <- cs$component[assignment[k]]
    } else {
      if (!length(active)) {
        z$status[k] <- "no_active_component"
        next
      }
      ell <- active[which.max(f$alpha[active, snp])]
    }
    w <- f$alpha_delta[ell, snp, ]
    if (any(!is.finite(w) | w < 0) || abs(sum(w) - f$alpha[ell, snp]) > 1e-7)
      stop("Invalid saved joint posterior for ", snps[k])
    if (sum(w) <= 0) {
      z$status[k] <- "zero_posterior_mass"
      next
    }
    a <- sem_delta(w, grid)
    z$delta[k] <- a$delta_mean
    z$lfsr[k] <- a$lfsr
    z$status[k] <- if (member) "ok" else "outside_cs"
  }
  z
}

extract_rows <- function(rows, files, s) {
  out <- data.frame(row = rows$row, status = rep("", nrow(rows)),
                    delta = rep(NA_real_, nrow(rows)), lfsr = rep(NA_real_, nrow(rows)),
                    pip = rep(NA_real_, nrow(rows)), stringsAsFactors = FALSE)
  if (!nrow(rows)) return(out)
  by_gene <- split(seq_len(nrow(rows)), rows$gene)
  parts <- vector("list", length(by_gene))
  for (k in seq_along(by_gene)) {
    gene <- names(by_gene)[k]
    g <- sem_read_gene(files[[gene]], s)
    if (!identical(attr(g, "gene"), gene)) stop("Incorrect gene identity for ", gene)
    ix <- by_gene[[k]]
    by_tissue <- split(ix, rows$tissue[ix])
    parts[[k]] <- do.call(rbind, lapply(names(by_tissue), function(t) {
      i <- by_tissue[[t]]
      v <- extract_tissue(g[[t]], rows$snp[i])
      if (is.null(g[[t]]) && t %in% names(attr(g, "tissue_errors"))) v$status <- "fit_error"
      data.frame(row = rows$row[i], v)
    }))
  }
  do.call(rbind, parts)
}

process_blocks <- function(plan, cache, worker, workers, assemble = FALSE) {
  if (assemble) pieces <- setNames(lapply(methods, function(m) vector("list", length(plan$groups))), methods)
  for (b in seq_along(plan$groups)) {
    if ((b - 1L) %% workers + 1L != worker) next
    genes <- plan$groups[[b]]
    req <- lapply(plan$requested, function(x) x[x$gene %in% genes, , drop = FALSE])
    files <- lapply(methods, function(m) {
      s <- plan$datasets[[m]]$settings
      g <- unique(req[[m]]$gene)
      pos <- match(g, s$gene_index$gene)
      if (anyNA(pos)) stop("Unmatched gene in ", m, " index.")
      if (!length(pos)) return(character())
      fn <- s$gene_index$file[pos]
      snap <- plan$datasets[[m]]$snapshot
      # Check only the files that this block needs, against the original summary.
      saved <- snap[match(fn, snap$file), , drop = FALSE]
      rownames(saved) <- NULL
      if (anyNA(saved$file)) stop("Requested fit outside the saved snapshot for ", m)
      sem_assert_snapshot(list(files = saved), s)
      setNames(file.path(s$results_dir, fn), g)
    })
    names(files) <- methods
    paths <- unlist(files, use.names = FALSE)
    sig <- list(schema = plan$schema, inputs = plan$inputs, variance_cut = variance_cut, genes = genes,
                files = stamp_files(paths), keys = lapply(req, function(x) x$row))
    path <- file.path(cache, sprintf("block_%04d.rds", b))
    saved <- if (file.exists(path)) readRDS(path) else NULL
    if (!identical(saved$signature, sig)) {
      if (assemble) stop("Missing or outdated extraction block ", b, ". Resume extraction first.")
      message("Reading block ", b, "/", length(plan$groups), " (", length(genes), " genes)")
      result <- list()
      for (m in methods)
        result[[m]] <- extract_rows(req[[m]], files[[m]], plan$datasets[[m]]$settings)
      if (!identical(sig$files, stamp_files(paths))) stop("Fit changed during extraction.")
      saved <- list(signature = sig, result = result)
      sem_save(saved, path)
    } else if (!assemble) message("Reused block ", b, "/", length(plan$groups))
    if (assemble) for (m in methods) {
      extra <- saved$result[[m]]
      if (!setequal(extra$row, req[[m]]$row) || anyDuplicated(extra$row)) stop("Invalid block ", b)
      pieces[[m]][[b]] <- extra
    }
  }
  if (assemble) for (m in methods) {
    extra <- do.call(rbind, pieces[[m]])
    if (!setequal(extra$row, plan$requested[[m]]$row)) stop("Incomplete extraction for ", m)
    if (length(extra$row)) {
      cols <- c("status", "delta", "lfsr", "pip")
      plan$datasets[[m]]$data[extra$row, cols] <- extra[cols]
    }
  }
  plan
}

# Match the same gene and SNP on both axes. Each key occurs at most once per page.
rules <- c(
  in_both_cs = "Lead of a high-purity CS in either tissue and a member of a reported CS in both tissues.",
  lead_either = "Lead of a high-purity CS in either tissue. No CS membership required in the other tissue.",
  lead_both = "The same SNP leads a high-purity CS for the same gene in both tissues.",
  method_union = "Lead of a high-purity CS under either prior in this tissue, matched by gene and SNP."
)
rules["lead_either_by_pip"] <- rules["lead_either"]
palette <- c("Both" = "#1A9850", "Neither" = "grey75", "X only" = "#2166AC",
             "Y only" = "#D73027", "Unavailable" = "grey30")
pip_groups <- c("Both high", "X high only", "Y high only", "Both low")
select_page <- function(plan, mx, my, tx, ty, rule) {
  n <- nrow(plan$keys)
  ix <- seq_len(n) + (tx - 1L) * n
  iy <- seq_len(n) + (ty - 1L) * n
  a <- plan$datasets[[mx]]$data
  b <- plan$datasets[[my]]$data
  xlead <- a$lead[ix]
  ylead <- b$lead[iy]
  k <- which(if (rule == "lead_both") xlead & ylead else xlead | ylead)
  x <- a[ix[k], , drop = FALSE]
  y <- b[iy[k], , drop = FALSE]
  sx <- x$status
  sy <- y$status
  outside <- sx == "outside_cs" | sy == "outside_cs"
  # Mutually exclusive exclusion counts, in the order below.
  reason <- rep("plotted", length(k))
  reason[!is.finite(x$delta) | !is.finite(y$delta)] <- "unavailable"
  if (rule == "in_both_cs") reason[outside] <- "outside"
  reason[sx == "snp_absent_after_qc" | sy == "snp_absent_after_qc"] <- "qc"
  reason[startsWith(sx, "forced_delta_zero") | startsWith(sy, "forced_delta_zero")] <- "forced"
  if (rule == "lead_either_by_pip") {
    reason[reason == "plotted" & (!is.finite(x$pip) | !is.finite(y$pip))] <- "missing_pip"
  }
  ok <- reason == "plotted"
  sx05 <- x$lfsr[ok] < lfsr_cut
  sy05 <- y$lfsr[ok] < lfsr_cut
  sig <- ifelse(is.na(sx05) | is.na(sy05), "Unavailable",
                ifelse(sx05 & sy05, "Both", ifelse(sx05, "X only", ifelse(sy05, "Y only", "Neither"))))
  pip <- 1L + 2L * (x$pip[ok] < pip_cut) + (y$pip[ok] < pip_cut)
  points <- data.frame(x = x$delta[ok], y = y$delta[ok], sig = sig, pip = pip)
  counts <- data.frame(rule = rule, method_x = mx, method_y = my,
    tissue_x = plan$tissues[tx], tissue_y = plan$tissues[ty],
    candidates = length(k), genes_plotted = length(unique(plan$keys$gene[k[ok]])),
    pairs_plotted = sum(ok), pairs_using_outside_cs = sum(outside & ok),
    excluded_forced = sum(reason == "forced"), excluded_qc = sum(reason == "qc"),
    excluded_outside_cs = sum(reason == "outside"), excluded_unavailable = sum(reason == "unavailable"),
    excluded_missing_pip = sum(reason == "missing_pip"),
    pip_both_high = sum(pip == 1L, na.rm = TRUE), pip_x_high_only = sum(pip == 2L, na.rm = TRUE),
    pip_y_high_only = sum(pip == 3L, na.rm = TRUE), pip_both_low = sum(pip == 4L, na.rm = TRUE),
    selection = unname(rules[rule]), row.names = NULL)
  list(points = points, counts = counts)
}

# Base PDF graphics, with a square panel in physical inches and the Slider colours.
fmt <- function(n) format(n, big.mark = ",", scientific = FALSE, trim = TRUE)
line_text <- function(x, y, label, width, size, font = 1, ...) {
  mult <- min(1, width / max(strwidth(label, cex = size, font = font), 0.01))
  text(x, y, label, cex = size * mult, font = font, ...)
}
draw_panel <- function(z, left, bottom, side, small = FALSE) {
  pos <- function(v) side * (v + 1.10) / 2.20
  grid <- pos(seq(-1, 1, by = 0.25))
  ticks <- seq(-1, 1, by = 0.5)
  ink <- "#303030"
  rect(left, bottom, left + side, bottom + side, col = "white", border = NA)
  grid_col <- rep(c("#E4E4E4", "#F0F0F0"), length.out = length(grid))
  segments(left + grid, bottom, left + grid, bottom + side, col = grid_col)
  segments(left, bottom + grid, left + side, bottom + grid, col = grid_col)
  segments(left + side/2, bottom, left + side/2, bottom + side, col = "grey60", lty = 2)
  segments(left, bottom + side/2, left + side, bottom + side/2, col = "grey60", lty = 2)
  at <- pos(ticks)
  rect(left, bottom, left + side, bottom + side, border = "#777777")
  segments(left + at, bottom, left + at, bottom - .04, col = ink)
  segments(left, bottom + at, left - .04, bottom + at, col = ink)
  ts <- if (small) .72 else .94
  text(left + at, bottom - .15, sprintf("%.1f", ticks), cex = ts, col = ink)
  text(left - .09, bottom + at, sprintf("%.1f", ticks), adj = c(1, .5), cex = ts, col = ink)
  if (!nrow(z)) {
    text(left + side/2, bottom + .73 * side, "No eligible pairs", cex = ts, col = ink)
  } else {
    # Keep coloured points visible where multiple pairs have very similar means.
    ord <- order(z$sig != "Neither")
    cols <- adjustcolor(palette, alpha.f = .65)[match(z$sig[ord], names(palette))]
    points(left + pos(z$x[ord]), bottom + pos(z$y[ord]), cex = if (small) .45 else .66,
           col = cols, pch = 16)
  }
}

draw_page <- function(page) {
  a <- page$counts
  z <- page$points
  split_pip <- a$rule == "lead_either_by_pip"
  between <- a$rule == "method_union"
  xx <- if (between) labels[[a$method_x]] else a$tissue_x
  yy <- if (between) labels[[a$method_y]] else a$tissue_y
  main <- paste(xx, "vs", yy)
  tag <- if (between) a$tissue_x else labels[[a$method_x]]
  par(mar = rep(0, 4), xaxs = "i", yaxs = "i", family = "Helvetica")
  plot.new()
  plot.window(c(0, 9), c(0, 8.55))
  line_text(.84, 8.26, main, 6.13, 1.48, adj = c(0, .5))
  line_text(8.70, 8.26, tag, 1.58, 1.08, col = "#474747", adj = c(1, .5))
  if (split_pip) {
    for (g in 1:4) {
      left <- c(.90, 4.18)[1L + (g - 1L) %% 2L]
      bottom <- if (g <= 2L) 5.06 else 1.76
      p <- z[z$pip == g, , drop = FALSE]
      text(left + 1.32, bottom + 2.81, sprintf("%s  (n = %s)", pip_groups[g], fmt(nrow(p))), cex = .96)
      draw_panel(p, left, bottom, 2.64, TRUE)
    }
  } else draw_panel(z, .84, 1.76, 6.16)
  line_text(3.92, 1.34, paste(xx, "posterior delta"), 6.5, 1.17)
  line_text(.19, 4.84, paste(yy, "posterior delta"), 6.0, 1.17, srt = 90)
  legend <- names(palette)[1:4]
  if ("Unavailable" %in% z$sig) legend <- names(palette)
  text(7.30, 5.62, paste("lfsr <", lfsr_cut), cex = 1.09, adj = c(0, .5))
  for (i in seq_along(legend)) {
    points(7.40, 5.62 - .315*i, pch = 16, col = adjustcolor(palette[i], .72), cex = .8)
    text(7.59, 5.62 - .315*i, legend[i], adj = c(0, .5), cex = .98)
  }
  if (split_pip) {
    text(7.30, 3.48, "High PIP", adj = c(0, .5), cex = 1.03)
    text(7.30, 3.20, sprintf("PIP >= %.2f", pip_cut), adj = c(0, .5), cex = .98)
  }
  segments(.31, 1.09, 8.69, 1.09, col = "#D1D1D1")
  line_text(.33, .91, paste("Selection  | ", rules[[a$rule]]), 8.31, 1, adj = c(0, .5), font = 2)
  detail <- if (a$rule %in% c("lead_both", "in_both_cs"))
    "If CSs overlap, use the containing component with highest SNP alpha." else
    "Outside CSs, use the component with highest SNP alpha among those with V > 1e-9."
  line_text(.33, .68, paste(sprintf("High purity requires min |r| >= %.2f.", purity_cut), detail),
            8.31, .93, adj = c(0, .5), col = "#383838")
  line_text(.33, .46, paste0("Both axes require an estimated, unforced delta. Colour shows lfsr only.",
                             if (split_pip) " Both PIPs must be available." else ""),
            8.31, .93, adj = c(0, .5), col = "#383838")
  line_text(.33, .20, sprintf("Plotted %s gene-SNP pairs from %s distinct genes   |   %s candidates   |   %s plotted outside CSs",
            fmt(a$pairs_plotted), fmt(a$genes_plotted), fmt(a$candidates), fmt(a$pairs_using_outside_cs)),
            8.31, .99, adj = c(0, .5))
}

write_book <- function(plan, out, mx, my, rule) {
  nt <- length(plan$tissues)
  if (mx == my) {
    pairs <- combn(seq_len(nt), 2L)
    path <- file.path(mx, paste0(rule, ".pdf"))
  } else {
    pairs <- rbind(seq_len(nt), seq_len(nt))
    path <- "npmle_vs_unimodal_union.pdf"
  }
  message("Writing ", path, " (", ncol(pairs), " pages)")
  counts <- NULL
  sem_atomic_write(file.path(out, path), function(tmp) {
    pdf(tmp, width = 9, height = 8.55, useDingbats = FALSE, onefile = TRUE,
        title = paste("Slider posterior delta", rule, mx, my), bg = "white")
    on.exit(dev.off())
    rows <- vector("list", ncol(pairs))
    for (i in seq_len(ncol(pairs))) {
      page <- select_page(plan, mx, my, pairs[1L, i], pairs[2L, i], rule)
      draw_page(page)
      rows[[i]] <- data.frame(pdf = path, page = i, page$counts)
    }
    counts <<- do.call(rbind, rows)
  })
  counts
}

render_all <- function(plan, out) {
  books <- list()
  scans <- list()
  for (m in methods) {
    d <- plan$datasets[[m]]
    scans[[m]] <- data.frame(method = m, indexed_genes = nrow(d$settings$gene_index),
                             delta_files_processed = d$scanned,
                             genes_with_a_high_purity_lead = d$seed_genes,
                             cross_tissue_errors = d$errors)
    if (d$errors > 0L) warning(m, " has ", d$errors, " upstream cross-tissue errors.")
    for (rule in c("in_both_cs", "lead_either", "lead_both", "lead_either_by_pip"))
      books[[length(books) + 1L]] <- write_book(plan, out, m, m, rule)
  }
  books[[length(books) + 1L]] <- write_book(plan, out, methods[1], methods[2], "method_union")
  sem_write(do.call(rbind, scans), file.path(out, "scan_counts.csv"))
  counts <- do.call(rbind, books)
  sem_write(counts, file.path(out, "plot_counts.csv"))
  message("Finished ", nrow(counts), " pages in ", length(books), " PDFs under ", out)
  invisible(counts)
}

function(project = "/project2/mstephens/wdenault/susie_mix", action = "all",
         worker = 1L, workers = 1L) {
  action <- match.arg(action, c("all", "prepare", "extract", "plot"))
  worker <- as.integer(worker)
  workers <- as.integer(workers)
  if (is.na(worker) || is.na(workers) || worker < 1L || worker > workers ||
      (action != "extract" && workers != 1L)) stop("Invalid worker number or count.")
  home <- file.path(normalizePath(project, winslash = "/", mustWork = TRUE), "slider_fit_npmle_unimod")
  out <- file.path(home, "summaries", "slider_selection")
  cache <- file.path(out, "cache")
  helper <- file.path(home, "runtime", "slider_em_utils.R")
  inputs <- stamp_files(c(file.path(home, "current", "manifest.rds"), helper,
                          file.path(home, "summaries", methods, "cross_tissue_summary.rds")))
  source(helper, local = environment(run_slider_selection))
  plan_path <- file.path(cache, "plan.rds")
  plan <- if (file.exists(plan_path)) readRDS(plan_path) else NULL
  if (!identical(plan$schema, 1L) || !identical(plan$inputs, inputs) ||
      !identical(plan$variance_cut, variance_cut)) {
    if (!action %in% c("all", "prepare")) stop("Inputs changed or plan is missing. Run prepare first.")
    message("Reading the two saved cross-tissue summaries")
    plan <- load_plan(home, inputs)
    if (!identical(inputs, stamp_files(inputs$path))) stop("Inputs changed while reading summaries.")
    sem_save(plan, plan_path)
  }
  message(length(plan$tissues), " tissues. ", length(plan$groups), " blocks of at most ", chunk_size,
          " genes. Extra SNP-tissue estimates requested:")
  for (m in methods) message("  ", m, ": ", nrow(plan$requested[[m]]))
  if (action %in% c("all", "extract")) process_blocks(plan, cache, worker, workers)
  if (!action %in% c("all", "plot")) return(invisible(NULL))
  plan <- process_blocks(plan, cache, 1L, 1L, assemble = TRUE)
  if (!identical(inputs, stamp_files(inputs$path))) stop("Inputs changed during extraction.")
  render_all(plan, out)
}
})

if (sys.nframe() == 0L) {
  args <- commandArgs(trailingOnly = TRUE)
  if (length(args) > 4L)
    stop("Usage: Rscript plot_slider_selection.R [project [all|prepare|extract|plot [worker workers]]]")
  do.call(run_slider_selection, as.list(args))
}
