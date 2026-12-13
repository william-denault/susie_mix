# Read-only comparison of two saved Slider runs. Requires slider_em_utils.R.
ps_scalar <- function(x, default = NA_real_) if (length(x) == 1L) x else default
ps_stamp <- function(path) {
  z <- file.info(path)
  data.frame(file = path, size = z$size, mtime = as.numeric(z$mtime), row.names = NULL)
}
ps_context <- function(s, side) {
  it <- s[[paste0("iteration_", side)]]
  if (length(it) != 1L || !is.finite(it) || it < 0 || it != as.integer(it)) stop("Invalid iteration.")
  sem_context(list(project_dir = s$project_dir, results_root = s[[paste0("root_", side)]],
    iteration = it, baseline_dir = "results", summary_root = s$output_dir, high_purity = 0.5))
}
ps_inventory <- function(ctx) {
  files <- sem_files(ctx)
  genes <- tools::file_path_sans_ext(basename(files))
  if (!is.null(ctx$gene_index)) {
    k <- match(basename(files), ctx$gene_index$file)
    if (anyNA(k)) stop("Unexpected result filenames outside inputs/genes.csv.")
    genes <- ctx$gene_index$gene[k]
  }
  if (anyDuplicated(genes)) stop("Duplicate gene identity in results.")
  data.frame(gene = genes, ps_stamp(files), stringsAsFactors = FALSE)
}
ps_prior <- function(fit) {
  g <- as.numeric(fit$delta_grid); p <- as.numeric(fit$delta_prior)
  if (length(g) != 17L || !isTRUE(all.equal(g, seq(-1, 1, length.out = 17), tolerance = 1e-12)) ||
      length(p) != 17L || any(!is.finite(p)) || any(p < 0) || abs(sum(p) - 1) > 1e-8)
    stop("Missing/invalid saved 17-point grid or actual delta_prior.")
  p
}
ps_extract <- function(x, s) {
  if (is.null(x)) return(list(status = "missing_tissue"))
  if (is.null(x$fit_slide_prior)) return(list(status = paste0("no_fit:", ps_scalar(x$status, "missing"))))
  f <- x$fit_slide_prior
  if (s$converged_only && !isTRUE(f$converged)) return(list(status = "excluded_not_converged"))
  ids <- sem_snps(f, x$predictor_map); pip <- sem_pip(f); prior <- ps_prior(f)
  if (any(abs(rowSums(f$alpha) - 1) > 1e-7)) stop("Alpha rows do not sum to one.")
  cs <- sem_cs(f)
  if (!is.null(s$cs_purity_min) && nrow(cs))
    cs <- cs[is.finite(cs$purity) & cs$purity >= s$cs_purity_min, , drop = FALSE]
  sets <- lapply(cs$cs_number, function(k) ids[f$sets$cs[[k]]])
  delta_status <- "missing_alpha_delta"
  cs_prob <- matrix(NA_real_, nrow(cs), 17L)
  if (!is.null(f$alpha_delta)) {
    if (!identical(dim(f$alpha_delta), c(dim(f$alpha), 17L))) stop("Invalid alpha_delta dimensions.")
    for (ell in seq_len(nrow(f$alpha))) {
      z <- matrix(f$alpha_delta[ell, , ], nrow = length(ids), ncol = 17L)
      if (any(!is.finite(z)) || any(z < 0) || any(abs(rowSums(z) - f$alpha[ell, ]) > 1e-7))
        stop("Invalid joint SNP/slider posterior.")
    }
    for (k in seq_len(nrow(cs))) {
      j <- f$sets$cs[[cs$cs_number[k]]]
      z <- colSums(matrix(f$alpha_delta[cs$component[k], j, , drop = FALSE], nrow = length(j), ncol = 17L))
      if (sum(z) <= 0) stop("Reported CS has zero posterior mass.")
      cs_prob[k, ] <- z / sum(z)
    }
    delta_status <- "ok"
  }
  if (nrow(cs)) {
    cs$lead_snp <- ids[cs$lead_index]; cs$lead_pip <- pip[cs$lead_index]
    cs$members <- vapply(sets, paste, collapse = ";", character(1))
    cs$delta_mean <- as.numeric(cs_prob %*% f$delta_grid)
    cs$p_zero <- cs_prob[, 9L]
    cs$lfsr <- apply(cs_prob,1,function(p)sum(p[9])+min(sum(p[1:8]),sum(p[10:17])))
  }
  average <- if (nrow(cs) && delta_status == "ok") colMeans(cs_prob) else rep(NA_real_, 17L)
  list(status = "ok", ids = ids, pip = pip, prior = prior, cs = cs, sets = sets,
    cs_prob = cs_prob, average = average, delta_status = delta_status,
    n = ps_scalar(x$n_ind, ps_scalar(x$n)), samples = x$sample_ids,
    converged = isTRUE(f$converged), fit_status = ps_scalar(x$status, if (isTRUE(f$converged)) "converged" else "not_converged"),
    elbo = ps_scalar(tail(f$elbo, 1)), sigma2 = ps_scalar(f$sigma2),
    n_effects = nrow(f$alpha), n_active = if (is.numeric(f$V)) sum(rep(f$V, length.out = nrow(f$alpha)) > 0) else NA_integer_)
}
ps_jaccard <- function(a, b) {
  u <- union(a, b)
  if (!length(u)) NA_real_ else length(intersect(a, b)) / length(u)
}
ps_samples <- function(a, b) {
  if (length(a$samples) && length(b$samples)) {
    if (anyDuplicated(a$samples) || anyDuplicated(b$samples)) return("mismatch")
    if (!setequal(as.character(a$samples), as.character(b$samples))) return("mismatch")
    if (is.finite(a$n) && is.finite(b$n) && a$n != b$n) return("mismatch")
    return("same_sample_ids")
  }
  if (is.finite(a$n) && is.finite(b$n)) return(if (a$n == b$n) "same_n_ids_unavailable" else "mismatch")
  "unavailable"
}
ps_pair <- function(a, b, gene, tissue, s) {
  key <- data.frame(gene = gene, tissue = tissue, stringsAsFactors = FALSE)
  common <- intersect(a$ids, b$ids)
  pa <- a$pip[match(common, a$ids)]; pb <- b$pip[match(common, b$ids)]
  diff <- pb - pa
  sample_check <- ps_samples(a, b)
  same_snps <- setequal(a$ids, b$ids)
  # Unknown sample IDs remain explicitly distinguishable from verified cohorts.
  primary <- same_snps && sample_check %in% c("same_sample_ids", "same_n_ids_unavailable")
  one <- nrow(a$cs) == 1L && nrow(b$cs) == 1L
  la <- a$cs$lead_snp; lb <- b$cs$lead_snp
  pairs <- data.frame(key, sample_check, same_snp_set = same_snps, primary_comparable = primary,
    converged_a = a$converged, converged_b = b$converged, n_a = a$n, n_b = b$n,
    n_snps_a = length(a$ids), n_snps_b = length(b$ids), n_common_snps = length(common),
    n_cs_a = nrow(a$cs), n_cs_b = nrow(b$cs), same_cs_count = nrow(a$cs) == nrow(b$cs),
    same_lead_set = setequal(la, lb), lead_set_jaccard = ps_jaccard(la, lb),
    cs_union_jaccard = ps_jaccard(unlist(a$sets), unlist(b$sets)),
    max_pip_a = max(a$pip), max_pip_b = max(b$pip),
    pip_correlation = if (length(common) > 1L && sd(pa) > 0 && sd(pb) > 0) cor(pa, pb) else NA_real_,
    mean_abs_pip_change = if (length(diff)) mean(abs(diff)) else NA_real_,
    max_abs_pip_change = if (length(diff)) max(abs(diff)) else NA_real_,
    n_pip_threshold_switches = sum((pa >= s$pip_threshold) != (pb >= s$pip_threshold)),
    prior_total_variation = sum(abs(a$prior - b$prior)) / 2,
    cs_delta_mean_a = sum(a$average * seq(-1, 1, length.out = 17)),
    cs_delta_mean_b = sum(b$average * seq(-1, 1, length.out = 17)),
    cs_delta_total_variation = sum(abs(a$average - b$average)) / 2,
    cs_lfsr_a = ps_lfsr(a$average), cs_lfsr_b = ps_lfsr(b$average),
    both_one_cs = one, one_cs_same_lead = if (one) la == lb else NA,
    one_cs_lead_distance_bp = if (one) sem_distance(la, lb) else NA_real_,
    elbo_a = a$elbo, elbo_b = b$elbo,
    elbo_difference_b_minus_a = if (primary) b$elbo - a$elbo else NA_real_,
    sigma2_a = a$sigma2, sigma2_b = b$sigma2,
    n_effects_a = a$n_effects, n_effects_b = b$n_effects,
    n_active_a = a$n_active, n_active_b = b$n_active)
  top <- order(-abs(diff), common)
  top <- head(top, s$top_snps_per_pair)
  snps <- if (length(top)) data.frame(key, snp = common[top], pip_a = pa[top], pip_b = pb[top],
    change_b_minus_a = diff[top], primary_comparable = primary) else data.frame()
  # All overlaps are exported: effect indices are NOT assumed to match across fits.
  overlaps <- sem_bind(lapply(seq_along(a$sets), function(i) sem_bind(lapply(seq_along(b$sets), function(j) {
    data.frame(key, cs_a = a$cs$cs[i], cs_b = b$cs$cs[j],
      component_a = a$cs$component[i], component_b = b$cs$component[j],
      jaccard = ps_jaccard(a$sets[[i]], b$sets[[j]]), same_lead = la[i] == lb[j],
      lead_a = la[i], lead_b = lb[j], lead_distance_bp = sem_distance(la[i], lb[j]),
      delta_mean_a = a$cs$delta_mean[i], delta_mean_b = b$cs$delta_mean[j],
      lfsr_a = a$cs$lfsr[i], lfsr_b = b$cs$lfsr[j],
      primary_comparable = primary)
  }))))
  priors <- sem_bind(lapply(c("a", "b"), function(side) {
    z <- if (side == "a") a else b
    data.frame(key, side, as.list(setNames(z$prior, sprintf("w_%02d", 1:17))), primary_comparable = primary)
  }))
  cs_rows <- sem_bind(lapply(c("a", "b"), function(side) {
    z <- if (side == "a") a else b
    if (!nrow(z$cs)) return(data.frame())
    data.frame(key, side, z$cs, z$cs_prob, check.names = FALSE)
  }))
  if (nrow(cs_rows)) names(cs_rows)[(ncol(cs_rows) - 16L):ncol(cs_rows)] <- sprintf("p_delta_%02d", 1:17)
  list(pairs = pairs, top_snps = snps, cs_overlaps = overlaps, priors_used = priors, credible_sets = cs_rows)
}
ps_gene <- function(gene, path_a, path_b, ca, cb, s) {
  read <- function(path, ctx) tryCatch(ps_cached_extract(path, ctx, s), error = identity)
  aa <- read(path_a, ca); bb <- read(path_b, cb)
  if (inherits(aa, "error") || inherits(bb, "error")) {
    return(list(audit = data.frame(gene, tissue = NA_character_, status_a = if (inherits(aa, "error")) conditionMessage(aa) else "read_ok",
      status_b = if (inherits(bb, "error")) conditionMessage(bb) else "read_ok", paired = FALSE)))
  }
  tissues <- sort(union(names(aa), names(bb)))
  if (!is.null(s$tissues)) tissues <- intersect(tissues, s$tissues)
  rows <- lapply(tissues, function(tissue) {
    extract <- function(x) if(is.null(x))list(status="missing_tissue")else x
    a <- extract(aa[[tissue]]); b <- extract(bb[[tissue]])
    paired <- a$status == "ok" && b$status == "ok"
    audit <- data.frame(gene, tissue, status_a = a$status, status_b = b$status, paired,
      stage_a = ps_scalar(attr(aa, "online_stage")), stage_b = ps_scalar(attr(bb, "online_stage")),
      batch_a = ps_scalar(attr(aa, "online_batch")), batch_b = ps_scalar(attr(bb, "online_batch")),
      prior_md5_a = ps_scalar(attr(aa, "prior_md5"), NA_character_), prior_md5_b = ps_scalar(attr(bb, "prior_md5"), NA_character_),
      delta_status_a = ps_scalar(a$delta_status, NA_character_), delta_status_b = ps_scalar(b$delta_status, NA_character_),
      fit_status_a = ps_scalar(a$fit_status, NA_character_), fit_status_b = ps_scalar(b$fit_status, NA_character_))
    ans <- if (paired) ps_pair(a, b, gene, tissue, s) else list()
    ans$audit <- audit; ans
  })
  keys <- unique(unlist(lapply(rows, names)))
  setNames(lapply(keys, function(k) sem_bind(lapply(rows, `[[`, k))), keys)
}
ps_initial <- function(ctx) {
  path <- file.path(ctx$results_root, "initial_priors.csv")
  if (!file.exists(path)) return(data.frame())
  z <- read.csv(path, stringsAsFactors = FALSE, check.names = FALSE)
  cols <- sprintf("w_%02d", 1:17)
  if (!all(c("tissue", cols) %in% names(z)) || anyNA(z$tissue) || anyDuplicated(z$tissue)) stop("Invalid initial_priors.csv.")
  p <- as.matrix(z[cols])
  if (!is.numeric(p) || any(!is.finite(p)) || any(p < 0) || any(abs(rowSums(p) - 1) > 1e-8)) stop("Invalid starting probabilities.")
  label <- "Saved initial prior"
  src <- file.path(ctx$results_root, "inputs/source_comparison.rds")
  if (file.exists(src)) {
    w <- readRDS(src)$weights
    for (i in seq_len(nrow(z))) {
      d <- w[w$tissue == z$tissue[i] & w$model == "Smooth", ]
      d <- d[order(d$delta), ]
      if (nrow(d) != 17L || any(!is.finite(d$fitted_mass)) ||
          !isTRUE(all.equal(as.numeric(d$delta), seq(-1, 1, length.out = 17), tolerance = 1e-12)) ||
          max(abs(p[i, ] - (0.8 * d$fitted_mass + 0.2 / 17))) > 1e-8)
        stop("Initial prior does not match the saved 80% Smooth + 20% uniform source.")
    }
    label <- "Initial: 80% Smooth + 20% uniform (verified)"
  }
  data.frame(z[c("tissue", cols)], reference_label = label, source_file = path)
}
ps_summarize <- function(tables) {
  z <- tables$pairs
  if (!nrow(z)) return(data.frame())
  mean_na <- function(x) if (any(is.finite(x))) mean(x[is.finite(x)]) else NA_real_
  sem_bind(lapply(c("All tissues", sort(unique(z$tissue))), function(tissue) {
    all <- if (tissue == "All tissues") z else z[z$tissue == tissue, , drop = FALSE]
    d <- all[all$primary_comparable, , drop = FALSE]
    data.frame(tissue, n_paired_fits = nrow(all), n_primary_comparable = nrow(d),
      n_sample_ids_verified = sum(d$sample_check == "same_sample_ids"),
      n_both_converged = sum(d$converged_a & d$converged_b),
      n_same_cs_count = sum(d$same_cs_count), pct_same_cs_count = 100 * mean_na(d$same_cs_count),
      n_same_leads = sum(d$same_lead_set), pct_same_leads = 100 * mean_na(d$same_lead_set),
      n_both_one_cs = sum(d$both_one_cs), pct_one_cs_same_lead = 100 * mean_na(d$one_cs_same_lead),
      mean_abs_pip_change = mean_na(d$mean_abs_pip_change), mean_max_abs_pip_change = mean_na(d$max_abs_pip_change),
      mean_prior_total_variation = mean_na(d$prior_total_variation),
      mean_cs_delta_total_variation = mean_na(d$cs_delta_total_variation))
  }))
}
ps_prior_curves <- function(priors) {
  if (!nrow(priors)) return(data.frame())
  p <- priors[priors$primary_comparable, , drop = FALSE]
  cols <- sprintf("w_%02d", 1:17)
  sem_bind(lapply(split(p, list(p$tissue, p$side), drop = TRUE), function(d) {
    w <- as.matrix(d[cols])
    data.frame(tissue = d$tissue[1], side = d$side[1], delta = seq(-1, 1, length.out = 17),
      mean = colMeans(w), minimum = apply(w, 2, min), maximum = apply(w, 2, max), n_fits = nrow(w))
  }))
}
ps_plots <- function(tables, initial, s, out) {
  if (!requireNamespace("ggplot2", quietly = TRUE)) stop("Install ggplot2 to generate sensitivity plots.")
  library(ggplot2)
  labels <- c(a = s$label_a, b = s$label_b); colors <- c(a = "#0072B2", b = "#D55E00")
  curves <- ps_prior_curves(tables$priors_used)
  plots <- list()
  if (nrow(curves)) {
    curves$marker <- ifelse(curves$mean < s$plot_zero_tol, "Below display threshold", "At or above display threshold")
    p <- ggplot(curves, aes(delta, mean, color = side, group = side)) +
      geom_ribbon(aes(ymin = minimum, ymax = maximum, fill = side), alpha = .12, colour = NA, show.legend = FALSE) +
      geom_line(linewidth = .65) + geom_point(aes(shape = marker), size = 1.3) +
      facet_wrap(~tissue, ncol = 4, scales = "free_y") +
      scale_color_manual(values = colors, labels = labels, name = NULL) + scale_fill_manual(values = colors) +
      scale_shape_manual(values = c("Below display threshold" = 16, "At or above display threshold" = 17), guide = "none") +
      labs(title = "Prior sensitivity: priors actually used in saved fits", x = "Slider value", y = "Prior probability",
        subtitle = "Line: mean over matched gene/tissue fits; shading: minimum to maximum (not a confidence interval)",
        caption = paste("Primary comparable pairs only. Minibatches need not match. Dots: probability <", format(s$plot_zero_tol), "; triangles: otherwise.")) +
      theme_bw(base_size = 10) + theme(legend.position = "bottom")
    if (nrow(initial)) {
      reference <- sem_bind(lapply(seq_len(nrow(initial)), function(i) data.frame(tissue = initial$tissue[i],
        delta = seq(-1, 1, length.out = 17), probability = as.numeric(unlist(initial[i, sprintf("w_%02d", 1:17)], use.names = FALSE)))))
      reference <- reference[reference$tissue %in% curves$tissue, ]
      p <- p + geom_line(data = reference, aes(delta, probability), inherit.aes = FALSE, color = "grey35", linetype = 3, linewidth = .55) +
        labs(caption = paste(unique(initial$reference_label), "shown as grey dotted line.\n",
          "Shading is variation across fitted priors, not uncertainty. Dots <", format(s$plot_zero_tol), "; triangles otherwise."))
    }
    plots$priors_used <- p
  }
  d <- tables$pairs
  if (nrow(d)) d <- d[d$primary_comparable, , drop = FALSE]
  if (nrow(d)) {
    base <- function(x, y, title) ggplot(d, aes(x = .data[[x]], y = .data[[y]])) +
      geom_abline(slope = 1, intercept = 0, color = "grey65", linetype = 2) +
      geom_point(alpha = .25, size = .65) + facet_wrap(~tissue, ncol = 4) +
      labs(title = title, x = s$label_a, y = s$label_b,
        caption = "Matched gene/tissue pairs with the same SNP set and compatible sample metadata; minibatches may differ.") + theme_bw(base_size = 10)
    plots$maximum_pip <- base("max_pip_a", "max_pip_b", "Maximum SNP PIP per gene/tissue") +
      coord_cartesian(xlim = c(0, 1), ylim = c(0, 1))
    plots$cs_counts <- base("n_cs_a", "n_cs_b", "Number of credible sets per gene/tissue")
    good <- is.finite(d$cs_delta_mean_a) & is.finite(d$cs_delta_mean_b)
    if (any(good)) {
      plots$slider_posterior <- base("cs_delta_mean_a", "cs_delta_mean_b", "Mean slider posterior across reported credible sets") +
        labs(subtitle = "Equal weight per retained CS; posterior conditional on membership in each CS") +
        coord_cartesian(xlim = c(-1, 1), ylim = c(-1, 1))
      dd <- d[good,,drop=FALSE]
      dd$significance <- ps_significance(dd$cs_lfsr_a,dd$cs_lfsr_b,s$lfsr_threshold)
      plots$slider_posterior <- ggplot(dd,aes(cs_delta_mean_a,cs_delta_mean_b,color=significance)) +
        geom_abline(slope=1,intercept=0,color="grey70",linetype=2) + geom_point(size=.75,alpha=.65) +
        facet_wrap(~tissue,ncol=4) + scale_color_manual(values=ps_colors,drop=FALSE) +
        coord_fixed(xlim=c(-1,1),ylim=c(-1,1)) + theme_bw(base_size=10) + theme(legend.position="bottom") +
        labs(title="Slider posterior sensitivity",x=s$label_a,y=s$label_b,color="lfsr < 0.05",
          subtitle="One point per gene/tissue; equal mixture of its reported CS posteriors",
          caption="lfsr is computed from that same mixture, not from the minimum lfsr across CSs. Zero-CS fits have no point.")
    }
    plots$pip_changes <- ggplot(d, aes(max_abs_pip_change)) + geom_histogram(binwidth = .025, boundary = 0, fill = "#0072B2") +
      facet_wrap(~tissue, ncol = 4, scales = "free_y") + theme_bw(base_size = 10) +
      labs(title = "Sensitivity of SNP PIPs", x = "Largest absolute PIP change within a gene/tissue", y = "Gene/tissue pairs")
  }
  height <- max(4.5, 2.35 * ceiling(length(unique(curves$tissue %||ps% d$tissue)) / 4))
  for (name in names(plots)) {
    ggsave(file.path(out, paste0(name, ".png")), plots[[name]], width = 14, height = height, dpi = 160, limitsize = FALSE)
    ggsave(file.path(out, paste0(name, ".pdf")), plots[[name]], width = 14, height = height, limitsize = FALSE)
    if (isTRUE(s$display_plots)) print(plots[[name]])
  }
  ov <- tables$cs_overlaps
  if(NROW(ov)) {
    ov <- ov[ov$primary_comparable & is.finite(ov$jaccard) & ov$jaccard>0 & is.finite(ov$delta_mean_a) & is.finite(ov$delta_mean_b),,drop=FALSE]
    if(nrow(ov)) {
      ov$significance<-ps_significance(ov$lfsr_a,ov$lfsr_b,s$lfsr_threshold)
      pp<-ggplot(ov,aes(delta_mean_a,delta_mean_b,color=significance))+
        geom_abline(slope=1,intercept=0,color="grey70",linetype=2)+geom_point(size=.75,alpha=.6)+
        facet_wrap(~tissue,ncol=4)+scale_color_manual(values=ps_colors,drop=FALSE)+coord_fixed(xlim=c(-1,1),ylim=c(-1,1))+
        theme_bw(base_size=10)+theme(legend.position="bottom")+
        labs(title="Posterior slider values for overlapping credible sets",x=s$label_a,y=s$label_b,color="lfsr < 0.05",
          caption="All CS pairs sharing at least one SNP; these are not assumed to be one-to-one effect matches.")
      for(ext in c("png","pdf"))ggsave(file.path(out,paste0("slider_posterior_overlapping_cs.",ext)),pp,width=14,height=height,dpi=160,limitsize=FALSE)
    }
  }
  list(curves = curves, plots = plots)
}
`%||ps%` <- function(a, b) if (length(a)) a else b
ps_run <- function(s) {
  if (!requireNamespace("ggplot2", quietly = TRUE)) stop("Install ggplot2 first: install.packages('ggplot2').")
  if (!is.null(s$cs_purity_min) && (length(s$cs_purity_min) != 1L || !is.finite(s$cs_purity_min) || s$cs_purity_min < 0 || s$cs_purity_min > 1)) stop("Invalid CS purity cutoff.")
  for (key in c("top_snps_per_pair", "publish_every_genes"))
    if (length(s[[key]]) != 1L || !is.finite(s[[key]]) || s[[key]] < 1 || s[[key]] != as.integer(s[[key]])) stop("Invalid ", key)
  if (length(s$pip_threshold) != 1L || !is.finite(s$pip_threshold) || s$pip_threshold < 0 || s$pip_threshold > 1 ||
      length(s$plot_zero_tol) != 1L || !is.finite(s$plot_zero_tol) || s$plot_zero_tol < 0) stop("Invalid plot/PIP threshold.")
  ca <- ps_context(s, "a"); cb <- ps_context(s, "b")
  ia <- ps_inventory(ca); ib <- ps_inventory(cb)
  out <- sem_path(s$output_dir, ca$project_dir)
  out <- normalizePath(out, winslash = "/", mustWork = FALSE)
  for (root in c(ca$results_root, cb$results_root)) {
    root <- normalizePath(root, winslash = "/", mustWork = TRUE)
    if (tolower(out) == tolower(root) || startsWith(tolower(out), paste0(tolower(root), "/"))) stop("Output must be outside input result roots.")
  }
  dir.create(file.path(out, "checkpoints"), recursive = TRUE, showWarnings = FALSE)
  inventory <- merge(ia, ib, by = "gene", all = TRUE, suffixes = c("_a", "_b"), sort = TRUE)
  inventory$available_a <- !is.na(inventory$file_a); inventory$available_b <- !is.na(inventory$file_b)
  sem_write(inventory, file.path(out, "input_inventory.csv"))
  both <- inventory[inventory$available_a & inventory$available_b, , drop = FALSE]
  if (!nrow(both)) stop("No common gene filenames/manifest identities. See input_inventory.csv.")
  initial <- ps_initial(ca)
  sem_write(initial, file.path(out, "initial_prior_reference.csv"))
  keys <- c("pairs", "audit", "priors_used", "credible_sets", "cs_overlaps", "top_snps")
  chunks <- vector("list", nrow(both)); reused <- 0L
  config <- s[c("tissues", "cs_purity_min", "converged_only", "pip_threshold", "top_snps_per_pair", "lfsr_threshold")]
  code <- file.path(ca$project_dir, "script/analysis_slider_npmle_unimod_reuse100_20261206", c("slider_em_utils.R", "prior_sensitivity_functions.R"))
  code_md5 <- tools::md5sum(code)
  if (anyNA(code_md5)) stop("Missing analysis helper files under the selected project directory.")
  index_row <- function(ctx, gene) if (is.null(ctx$gene_index)) NULL else ctx$gene_index[ctx$gene_index$gene %in% gene, , drop = FALSE]
  publish <- function(n, final = FALSE) {
    tables <- setNames(lapply(keys, function(k) sem_bind(lapply(chunks[seq_len(n)], `[[`, k))), keys)
    for (k in keys) sem_write(tables[[k]], file.path(out, paste0(k, ".csv")))
    summary <- ps_summarize(tables)
    sem_write(summary, file.path(out, "sensitivity_summary.csv"))
    metadata <- list(settings = s, processed_genes = n, selected_genes = nrow(both), analysis_complete = final,
      reused_checkpoints = reused, inputs = inventory, timestamp = format(Sys.time(), tz = "UTC", usetz = TRUE),
      note = "Descriptive sensitivity between saved runs; no equal-minibatch requirement, no refits, no claim of isolated causal prior effects or complete RCC iterations.")
    ans <- list(output_dir = out, tables = tables, summary = summary, initial = initial, metadata = metadata)
    sem_save(ans, file.path(out, "prior_sensitivity.rds")); ans
  }
  for (i in seq_len(nrow(both))) {
    r <- both[i, ]
    signature <- list(schema = 1L, code_md5 = code_md5, config = config, iterations = c(ca$iteration, cb$iteration),
      input = ps_stamp(c(r$file_a, r$file_b)), gene = r$gene,
      gene_index_a = index_row(ca, r$gene), gene_index_b = index_row(cb, r$gene))
    if (!identical(signature$input$size, c(r$size_a, r$size_b)) ||
        !identical(signature$input$mtime, c(r$mtime_a, r$mtime_b))) stop("Input changed after inventory: ", r$gene, ". Rerun on a stable snapshot.")
    path <- file.path(out, "checkpoints", paste0(utils::URLencode(r$gene, reserved = TRUE), ".rds"))
    old <- if (s$resume && file.exists(path)) tryCatch(readRDS(path), error = function(e) NULL) else NULL
    if (!is.null(old) && identical(old$signature, signature)) {
      chunks[[i]] <- old$tables; reused <- reused + 1L
    } else {
      chunks[[i]] <- ps_gene(r$gene, r$file_a, r$file_b, ca, cb, s)
      if (!identical(signature$input, ps_stamp(c(r$file_a, r$file_b)))) stop("Input changed during extraction: ", r$gene, ". Rerun to refresh its checkpoint.")
      sem_save(list(signature = signature, tables = chunks[[i]]), path)
    }
    if (i %% s$publish_every_genes == 0L) {
      publish(i); message("Compared ", i, "/", nrow(both), " genes; reused ", reused, ".")
    }
  }
  ans <- publish(nrow(both), TRUE)
  plotted <- ps_plots(ans$tables, initial, s, out)
  sem_write(plotted$curves, file.path(out, "prior_curves.csv"))
  writeLines(capture.output(sessionInfo()), file.path(out, "sessionInfo.txt"))
  message("Paired fits: ", nrow(ans$tables$pairs), "; input-only genes are recorded in input_inventory.csv.")
  ans$plots <- plotted$plots
  invisible(ans)
}

# Compact cache shared by the six pair comparisons. Retains no alpha_delta arrays.
ps_lfsr <- function(p) if(length(p)!=17L||any(!is.finite(p)))NA_real_ else p[9]+min(sum(p[1:8]),sum(p[10:17]))
ps_colors <- c("Neither"="grey75","X only"="#2166AC","Y only"="#D73027","Both"="#1A9850","Unavailable"="grey30")
ps_significance <- function(x,y,threshold=.05) {
  z<-ifelse(!is.finite(x)|!is.finite(y),"Unavailable",ifelse(x<threshold & y<threshold,"Both",ifelse(x<threshold,"X only",ifelse(y<threshold,"Y only","Neither"))))
  factor(z,levels=names(ps_colors))
}
ps_cached_extract <- function(path,ctx,s) {
  extract<-function() {
    raw<-sem_read_gene(path,ctx)
    z<-lapply(raw,function(x)tryCatch(ps_extract(x,s),error=function(e)list(status=paste0("invalid_fit:",conditionMessage(e)))))
    for(n in c("online_stage","online_batch","prior_md5"))attr(z,n)<-attr(raw,n)
    z
  }
  if(is.null(s$extraction_cache))return(extract())
  code<-file.path(ctx$project_dir,"script/analysis_slider_npmle_unimod_reuse100_20261206",c("prior_sensitivity_functions.R","slider_em_utils.R"))
  sig<-list(input=ps_stamp(path),iteration=ctx$iteration,gene_index=if(is.null(ctx$gene_index))NULL else ctx$gene_index[ctx$gene_index$file==basename(path),,drop=FALSE],
    purity=s$cs_purity_min,converged=s$converged_only,code=tools::md5sum(code))
  # Filename includes a hash of the input path; signatures validate its content snapshot.
  token<-tempfile();writeLines(normalizePath(path,winslash="/",mustWork=TRUE),token)
  id<-unname(tools::md5sum(token));unlink(token)
  dest<-file.path(s$extraction_cache,paste0(id,".rds"))
  old<-if(file.exists(dest))tryCatch(readRDS(dest),error=function(e)NULL)else NULL
  if(!is.null(old)&&identical(old$signature,sig))return(old$data)
  z<-extract()
  if(!identical(sig$input,ps_stamp(path)))stop("Fit changed during compact extraction.")
  dir.create(dirname(dest),recursive=TRUE,showWarnings=FALSE)
  sem_save(list(signature=sig,data=z),dest);z
}
