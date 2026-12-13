# Panel data and base-R PDF graphics for the consolidated Slider scan.
# Source runtime/slider_em_utils.R first. All original inputs are read-only.
# Only PLINK scratch files are created here. The caller owns the PDF device.

cp_load_inputs <- function(home) {
  m <- readRDS(file.path(home, "current", "manifest.rds"))
  impl <- new.env(parent = environment(cp_load_inputs))
  for (f in c("scan_core.R", "fit_helpers.R"))
    source(file.path(home, "runtime", "scan", f), local = impl)
  if (!requireNamespace("data.table", quietly = TRUE))
    stop("The scan's data.table package is required for PLINK extraction.")
  data.table::setDTthreads(1L)
  path <- file.path(m$cache, "inputs", "covariates.rds")
  if (!file.exists(path) || !identical(unname(tools::md5sum(path)), m$proof$covariates))
    stop("Original expression covariates missing or changed: ", path)
  list(m = m, cov = as.data.frame(readRDS(path)), impl = impl)
}

cp_gene_inputs <- function(shared, gene, scratch = tempdir()) {
  if (inherits(shared, "error")) stop(shared)
  m <- shared$m
  index <- m$genes$index[match(gene, m$genes$gene)]
  if (length(index) != 1L || is.na(index)) stop("Gene missing from the original manifest.")
  path <- file.path(m$cache, "inputs/genes", sprintf("gene_%06d.rds", index))
  proof <- m$proof$gene_files
  k <- match(index, proof$index)
  fi <- file.info(path)
  if (is.na(k) || !isTRUE(fi$size == proof$size[k] && as.numeric(fi$mtime) == proof$mtime[k]))
    stop("Original cached expression file missing or changed for ", gene)
  input <- readRDS(path)
  meta <- input$metadata
  if (!isTRUE(meta$index == index && meta$gene == gene && meta$status == "ready"))
    stop("Invalid frozen expression metadata for ", gene)
  cov <- shared$cov
  if (!identical(as.character(cov$SAMPID), input$sample_ids) || nrow(cov) != length(input$count))
    stop("Original expression samples differ from the covariates.")
  cov$count <- input$count
  if (!dir.exists(scratch)) stop("Missing extraction scratch directory.")
  # Use exactly the worker's biallelic extraction, minor-allele flip and QC.
  geno <- shared$impl$em_extract(meta, m$ready, m$settings, scratch)$X
  list(gene = gene, X = geno, cov = cov, settings = m$settings, ia_pheno = shared$impl$ia_pheno)
}

# Same two coefficients per SNP as coef.susie_slide for a fixed discrete prior.
# The heterozygote coefficient uses the joint E(beta * delta), so multiplying
# two separate posterior means would give the wrong adjustment.
cp_lead_coefficients <- function(f, j) {
  if (is.null(f$delta_prior) || !identical(dim(f$alpha), dim(f$mu_delta)) ||
      !identical(dim(f$alpha), dim(f$mu))) stop("Saved joint effect coefficients unavailable.")
  scale <- f$X_column_scale_factors[j]
  if (length(scale) != length(j) || any(!is.finite(scale) | scale <= 0))
    stop("Missing or invalid genotype scales for lead effects.")
  a <- f$alpha[, j, drop = FALSE]
  b <- colSums(a * f$mu[, j, drop = FALSE]) / scale
  h <- colSums(a * f$mu_delta[, j, drop = FALSE]) / scale
  if (any(!is.finite(c(b, h)))) stop("Nonfinite lead coefficients.")
  cbind(additive = b, heterozygote = h)
}

cp_expression <- function(gene_data, gene, tissue, slider, ids, leads) {
  if (inherits(gene_data, "error")) stop(gene_data)
  if (!identical(gene_data$gene, gene)) stop("Missing or mismatched gene input.")
  s <- gene_data$settings
  cov <- gene_data$cov
  pheno <- gene_data$ia_pheno(cov[cov$SMTS == tissue, , drop = FALSE], rownames(gene_data$X), s$min_samples)
  if (!identical(pheno$status, "ok") || !length(pheno$ids) ||
      !identical(as.character(slider$sample_ids), pheno$ids) || length(pheno$y) != length(pheno$ids))
    stop("Reconstructed tissue samples differ from the saved Slider fit.")
  X <- gene_data$X[pheno$ids, , drop = FALSE]
  sx <- colSums(X)
  X <- X[, sx >= s$min_n_rec & colSums(X * X) - sx * sx / nrow(X) > 0, drop = FALSE]
  if (!identical(colnames(X), ids)) stop("Reconstructed tissue SNPs differ from the saved Slider fit.")
  counts <- cbind(colSums(X == 0), colSums(X == 1), colSums(X == 2))
  f <- slider$fit_slide_prior
  if (!isTRUE(all.equal(counts, f$genotype_counts[, as.character(0:2), drop = FALSE], check.attributes = FALSE)))
    stop("Genotype counts or allele orientation differ from the saved Slider fit.")
  # A lead shared by overlapping CSs contributes exactly once. Keep the
  # original response location and omit the focal lead from the adjustment.
  j <- unique(leads$lead_index)
  g <- unname(X[, j, drop = FALSE])
  y <- matrix(as.numeric(pheno$y), nrow(g), ncol(g))
  if (length(j) > 1L) {
    cf <- cp_lead_coefficients(f, j)
    contrib <- sweep(g, 2, cf[, "additive"], "*") +
      sweep(1 * (g == 1), 2, cf[, "heterozygote"], "*")
    y <- y - rowSums(contrib) + contrib
  }
  if (any(!is.finite(y)) || any(!g %in% 0:2)) stop("Invalid expression or genotype.")
  # No subject identifiers or fitted objects are stored in the page data.
  list(g = unname(g), y = unname(y), column = match(leads$lead_index, j))
}

cp_profile <- function(f, ids, tab, slider = FALSE) {
  pos <- sem_coordinates(ids)
  if (anyNA(pos) || length(unique(pos$chromosome)) != 1L)
    stop("Cannot identify chromosome and base-pair positions for all SNPs.")
  k <- sem_selected_cs(f)
  sig <- integer(length(ids))
  if (slider) for (i in which(!is.na(k) & !f$delta_forced)) {
    d <- sem_delta(f$alpha_delta[tab$component[k[i]], i, ], f$delta_grid)
    if (d$lfsr < .05) sig[i] <- sign(d$delta_mean)
  }
  # Raw marginal PIPs preserve a meaningful baseline profile when n_cs = 0.
  list(position = pos$position / 1e6, chromosome = pos$chromosome[1], pip = sem_pip(f),
       member = k, sig = sig, cs = tab$cs, lead = tab$lead_index, purity = tab$purity,
       n_high = sum(is.finite(tab$purity) & tab$purity > .5))
}

cp_build_case <- function(slider, additive, gene_data, gene, tissue, method) {
  f <- slider$fit_slide_prior
  if (is.null(f)) stop("Missing Slider fit.")
  ids <- sem_snps(f, slider$predictor_map)
  leads <- sem_cs_rows(f, slider$predictor_map, gene, tissue, list(high_purity = .5))
  if (!nrow(leads)) stop("No reported Slider credible sets for this case.")
  sp <- cp_profile(f, ids, leads, TRUE)
  bp <- tryCatch({
    if (inherits(additive, "error")) stop(additive)
    if (is.null(additive$susie_add)) stop("No comparable baseline fit.")
    a <- additive$susie_add
    n1 <- if (length(additive$n_ind)) additive$n_ind else additive$n
    n2 <- if (length(slider$n_ind)) slider$n_ind else slider$n
    if (length(n1) && length(n2) && isTRUE(n1 != n2)) stop("Baseline sample count differs.")
    if (length(additive$sample_ids) && length(slider$sample_ids) &&
        !identical(as.character(additive$sample_ids), as.character(slider$sample_ids)))
      stop("Baseline sample identities or order differ.")
    ans <- cp_profile(a, sem_snps(a, additive$add_predictor_map), sem_cs(a))
    if (!identical(ans$chromosome, sp$chromosome)) stop("Baseline chromosome differs.")
    ans
  }, error = identity)
  exp <- tryCatch(cp_expression(gene_data, gene, tissue, slider, ids, leads), error = identity)
  base_msg <- if (inherits(bp, "error")) conditionMessage(bp) else ""
  exp_msg <- if (inherits(exp, "error")) conditionMessage(exp) else ""
  if (inherits(bp, "error")) bp <- NULL
  if (inherits(exp, "error")) exp <- NULL
  list(gene = gene, tissue = tissue, method = method, leads = leads, slider = sp,
       additive = bp, expression = exp, baseline_message = base_msg, expression_message = exp_msg,
       n_slider = sp$n_high, n_additive = if (is.null(bp)) NA_integer_ else bp$n_high,
       n = length(slider$sample_ids), converged = isTRUE(f$converged),
       status = if (is.null(exp)) "pip_only" else "ok",
       message = paste(c(base_msg[nzchar(base_msg)], exp_msg[nzchar(exp_msg)]), collapse = " | "))
}

# All plot coordinates are in inches on a 12 x 11 inch reference page.
# The same drawing code is used when grouping by CS counts, lfsr or tissue.
cp_ink <- "#183247"
cp_muted <- "#456076"
cp_grid <- "#DFE6EB"
cp_set_colors <- c("#00766B", "#9551A5", "#926219", "#3D5DB1", "#A53E5E",
                   "#517B22", "#267C9B", "#52488A", "#AD4A19", "#5D696F")
cp_color <- function(k) cp_set_colors[1L + (k - 1L) %% length(cp_set_colors)]
cp_text <- function(x, y, label, width, size = 10, col = cp_ink, font = 1, adj = 0, ...) {
  size <- size / par("ps")
  # Long GTEx tissue names and multi-base variant labels must stay in-panel.
  label <- iconv(as.character(label), to = "ASCII//TRANSLIT", sub = "?")
  w <- max(.001, strwidth(label, cex = size, font = font))
  text(x, y, label, cex = size * min(1, width / w), font = font, col = col, adj = c(adj, .5), ...)
}

cp_label_positions <- function(x, left, right) {
  if (!length(x)) return(x)
  # Keep CS labels legible at coincident or closely spaced lead positions.
  gap <- min(.40, (right - left) / length(x))
  ord <- order(x)
  offset <- (seq_along(x) - 1L) * gap
  z <- cummax(pmax(left, x[ord] - offset))
  x[ord] <- pmin(z, right - max(offset)) + offset
  x
}

cp_draw_profile <- function(profile, name, left, right, xlim, missing = "") {
  bot <- 7.40
  top <- 9.23
  cp_text(left, 9.90, name, 2.6, 13, font = 2)
  if (is.null(profile)) {
    rect(left, bot, right, 9.65, col = "#F6F8F9", border = cp_grid)
    cp_text((left + right)/2, 8.71, "Baseline unavailable", 4.6, 12, font = 2, adj = .5)
    cp_text((left + right)/2, 8.38, substr(missing, 1L, 80L), 4.6, 9, col = cp_muted, adj = .5)
    return(invisible(NULL))
  }
  cp_text(right, 9.90, sprintf("%d high-purity / %d reported CSs", profile$n_high, length(profile$cs)),
          2.55, 10.2, col = cp_muted, adj = 1)
  xx <- function(u) left + .12 + (u - xlim[1]) / diff(xlim) * (right - left - .24)
  ymax <- max(0.001, profile$pip)
  ticks <- pretty(c(0, ymax), n = 4)
  ticks <- ticks[ticks >= 0 & ticks <= 1]
  yy <- function(v) bot + .06 + v / max(ymax, ticks) * (top - bot - .15)
  yt <- yy(ticks)
  segments(left, yt, right, yt, col = cp_grid)
  text(left - .075, yt, format(ticks, trim = TRUE, scientific = FALSE),
       cex = 8.5/par("ps"), col = cp_muted, adj = c(1, .5))
  cp_text(left - .51, (top + bot)/2, "PIP", 1.1, 10, col = cp_muted, adj = .5, srt = 90)
  xt <- pretty(xlim, n = 5)
  xt <- xt[xt >= xlim[1] & xt <= xlim[2]]
  if (!length(xt)) xt <- mean(xlim)
  segments(xx(xt), bot, xx(xt), bot - .04, col = cp_muted)
  text(xx(xt), bot - .145, format(xt, trim = TRUE, scientific = FALSE), cex = 8.5/par("ps"), col = cp_muted)
  cp_text((left + right)/2, bot - .36, paste("Chromosome", profile$chromosome, "(Mb)"),
          4.8, 10, col = cp_muted, adj = .5)
  x <- xx(profile$position)
  y <- yy(profile$pip)
  member <- which(!is.na(profile$member))
  points(x, y, pch = 16, col = "#5D748777", cex = .47)
  if (length(member)) {
    fill <- c("#2166AC", cp_ink, "#C33F28")[profile$sig[member] + 2L]
    points(x[member], y[member], pch = 21, col = cp_color(profile$member[member]),
           bg = fill, cex = .97, lwd = 1.1)
    j <- profile$lead
    labs <- cp_label_positions(x[j], left + .14, right - .14)
    # A separate mark per reported set retains overlapping CS assignments.
    segments(labs, 9.40, x[j], y[j] + .07, col = adjustcolor(cp_color(seq_along(j)), alpha.f = .64),
             lwd = .72)
    text(labs, 9.53, profile$cs, cex = 9/par("ps"), font = 2, col = cp_color(seq_along(j)))
    points(x[j], y[j], pch = 1, col = cp_color(seq_along(j)), lwd = 1.5, cex = 1.38)
  }
}

cp_lfsr <- function(x) {
  if (!is.finite(x)) return("NA")
  if (x < .001) return("<.001")
  sub("^0", "", formatC(x, digits = 3, format = "fg", flag = "#"))
}

cp_draw_expression <- function(case, k, x0, x1, y0, y1, ylim, ticks, focus) {
  z <- case$leads[k, ]
  lead <- z$lead_snp
  bg <- if (focus) "#F0F8F7" else "#F5F7F9"
  rect(x0, y1 - .41, x1, y1, border = NA, col = bg)
  rect(x0, y1 - .41, x0 + .045, y1, border = NA, col = cp_color(k))
  cp_text(x0 + .105, y1 - .112, paste0(z$cs, "    ", lead, if (focus) "  *" else ""),
          x1 - x0 - .21, 10.6, font = 2, col = cp_color(k))
  delta <- if (isTRUE(z$lead_delta_forced)) "forced 0" else sprintf("%+.3f", z$lead_delta_mean)
  metrics <- paste0("PIP ", sprintf("%.3f", z$lead_pip), "    delta ", delta,
                    "    lead lfsr ", cp_lfsr(z$lead_lfsr), "    CS lfsr ", cp_lfsr(z$cs_lfsr),
                    "    purity ", sprintf("%.2f", z$purity))
  cp_text(x0 + .105, y1 - .305, metrics, x1 - x0 - .18, 9.2)
  dat <- case$expression
  if (is.null(dat)) {
    cp_text((x0 + x1)/2, (y0 + y1)/2 - .17, "Expression unavailable", x1 - x0 - .3, 10, cp_muted, adj = .5)
    return(invisible(NULL))
  }
  column <- dat$column[k]
  v <- dat$y[, column]
  g <- dat$g[, column]
  left <- x0 + .30
  right <- x1 - .05
  top <- y1 - .49
  bottom <- y0 + .22
  yy <- function(q) bottom + (q - ylim[1]) / diff(ylim) * (top - bottom)
  segments(left, yy(ticks), right, yy(ticks), col = ifelse(ticks == 0, "#B5C3CE", cp_grid))
  text(left - .06, yy(ticks), format(ticks, trim = TRUE), adj = c(1, .5),
       cex = 8.4/par("ps"), col = cp_muted)
  slot <- (right - left)/3
  for (i in 0:2) {
    p <- left + (i + .5) * slot
    values <- v[g == i]
    n <- length(values)
    cp_text(p, y0 + .075, paste0(i, "  (n=", n, ")"), slot - .025, 9, cp_muted, adj = .5)
    if (!n) next
    # Stable jitter leaves the global random-number stream untouched.
    bounds <- yy(grDevices::boxplot.stats(values, do.conf = FALSE, do.out = FALSE)$stats)
    w <- min(.25, slot * .24)
    segments(p, bounds[1], p, bounds[5], col = "#355E7C")
    segments(p - w*.44, bounds[c(1,5)], p + w*.44, bounds[c(1,5)], col = "#355E7C")
    rect(p - w, bounds[2], p + w, bounds[4],
         col = c("#DFEDF8", "#9DC4E4", "#5686B6")[i + 1L], border = "#355E7C")
    jitter <- (seq_along(values) * .61803398875) %% 1 - .5
    points(p + jitter * 1.75 * w, yy(values), pch = 21, col = "#1D334D70", bg = "#FFFFFF80",
           cex = if (top - bottom < 1.8) .35 else .54, lwd = .55)
    segments(p - w, bounds[3], p + w, bounds[3], col = cp_ink, lwd = 1.3)
    points(p, yy(mean(values)), pch = 23, bg = "#F6972F", col = "#7A350E", cex = 1.02)
  }
}

cp_draw_case <- function(case, criterion, focus_snps = character()) {
  leads <- case$leads
  n <- nrow(leads)
  stopifnot(n > 0L)
  par(mar = rep(0, 4), xaxs = "i", yaxs = "i", family = "Helvetica")
  plot.new()
  plot.window(c(0, 12), c(0, 11))
  prior <- if (tolower(case$method) == "npmle") "NPMLE" else "Unimodal"
  cp_text(.35, 10.62, paste(case$gene, case$tissue, sep = "   /   "), 7.4, 18.5, font = 2)
  tag <- sprintf("%s   |   %s samples   |   %s", prior, if (case$n) case$n else "NA",
                 if (case$converged) "Slider converged" else "Check Slider convergence")
  cp_text(11.65, 10.62, tag, 3.82, 10.5, if (case$converged) cp_muted else "#90361A", adj = 1)
  segments(.35, 10.28, 11.65, 10.28, col = cp_grid)
  lim <- range(c(case$slider$position, case$additive$position))
  if (diff(lim) == 0) lim <- lim + c(-.001, .001)
  cp_draw_profile(case$additive, "SuSiE 1.0", .79, 5.78, lim, case$baseline_message)
  cp_draw_profile(case$slider, paste("SuSiE Slider", prior, sep = "  /  "), 6.67, 11.66, lim)
  cp_text(.35, 6.73, "Marginal PIPs on independent scales. Rings mark CS members. Labels point to CS leads.",
          6.15, 9.65, cp_muted)
  cp_text(6.84, 6.73, "Slider delta at lfsr < 0.05", 2.28, 9.65, cp_muted)
  points(c(9.19, 10.46), c(6.73, 6.73), pch = 16, col = c("#2166AC", "#C33F28"))
  cp_text(9.31, 6.73, "Negative", 1, 9.7)
  cp_text(10.58, 6.73, "Positive", 1, 9.7)
  segments(.35, 6.50, 11.65, 6.50, col = cp_grid)
  adj <- length(unique(leads$lead_snp)) > 1L
  heading <- if (adj) "Conditional normalized expression" else "Normalized expression"
  cp_text(.35, 6.25, paste(heading, "by Slider lead genotype"), 6.9, 13.1, font = 2)
  focus <- leads$lead_snp %in% focus_snps
  cp_text(11.65, 6.25, paste0(if (any(focus)) "* Selected lead   |   " else "", "Orange diamonds mark group means"),
          4.23, 9.75, cp_muted, adj = 1)
  nc <- if (n <= 3L) n else if (n == 4L) 2L else max(3L, ceiling(n/3))
  nr <- ceiling(n/nc)
  dx <- if (n == 1L) 7.9 else 11.5/nc
  dy <- 5.10/nr
  ylim <- if (is.null(case$expression)) c(-1,1) else extendrange(case$expression$y, f = .04)
  ticks <- pretty(ylim, n = if (nr >= 3L) 3 else 5)
  ticks <- ticks[ticks >= ylim[1] & ticks <= ylim[2]]
  for (i in seq_len(n)) {
    row <- (i - 1L) %/% nc
    col <- (i - 1L) %% nc
    span <- min(nc, n - row * nc)
    left <- 6 + (col - span/2) * dx + .10
    top <- 6.00 - row * dy
    cp_draw_expression(case, i, left, left + dx - .20, top - dy + .13, top, ylim, ticks, focus[i])
  }
  segments(.35, .84, 11.65, .84, col = cp_grid)
  cp_text(.35, .67, paste("Selection  | ", criterion), 11.30, 10.45, font = 2)
  cp_text(.35, .42, paste0("High-purity counts use min |r| > 0.50. All reported Slider CSs are shown. ",
                           "Genotypes 0, 1 and 2 count copies of the globally minor allele."), 11.3, 9.45, cp_muted)
  note <- if (is.null(case$expression)) paste("Expression unavailable.", substr(case$expression_message, 1L, 150L)) else
    if (adj) "Each panel subtracts the saved additive and heterozygote contributions of every other distinct Slider lead from normalized expression." else
      "This case has one distinct Slider lead. Expression uses the original normalization and sex adjustment."
  cp_text(.35, .18, note, 11.3, 9.45, if (is.null(case$expression)) "#90361A" else cp_muted)
  invisible(NULL)
}
