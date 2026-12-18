# Read-only case selection. Use the same sem_high_purity_cs_counts() as stage 08
# (runtime/agreement_plot_functions.R) and sem_bind() from slider_em_utils.R.
# "More" counts reported CSs with minimum |r| strictly > 0.5 in comparable
# gene/tissue pairs. Both lfsr screens use all reported Slider CSs independently.
cs_select_cases <- function(delta, agreement, method) {
  method <- match.arg(method, c("npmle", "unimodal"))
  s <- delta$metadata$settings
  a <- agreement$metadata$settings
  if (!isTRUE(delta$metadata$progress$complete) ||
      !isTRUE(agreement$metadata$progress$complete))
    stop("Incomplete delta or agreement summary for ", method)
  if (!identical(basename(s$results_root), method) ||
      !identical(s$results_dir, a$results_dir) || !identical(s$iteration, a$iteration) ||
      !identical(delta$metadata$files, agreement$metadata$source_summary$files))
    stop("Delta and agreement summaries must refer to the same saved ", method, " fits.")
  region_key <- function(x) if (nrow(x)) paste(x$gene, x$tissue, sep = "\r") else character()
  cs_key <- function(x) if (nrow(x)) paste(region_key(x), x$cs, sep = "\r") else character()
  regions <- agreement$results
  region_ids <- region_key(regions)
  if (anyDuplicated(region_ids)) stop("Duplicate gene/tissue rows in agreement summary.")
  valid <- regions[which(regions$status == "comparable"),
                   c("gene", "tissue", "n_cs_additive", "n_cs_slider"), drop = FALSE]
  # Preserve true zero-CS fits in the denominator. No convergence, TSS or
  # purity filter on regions, and no cap on either model's CS count.
  if (nrow(valid)) {
    small <- if (NROW(agreement$cs))
      agreement$cs[c("gene", "tissue", "model", "cs", "purity")] else data.frame()
    hp <- sem_high_purity_cs_counts(valid, small, purity_threshold = 0.5)
    counts <- hp$regions
    distribution <- hp$count_distribution
  } else {
    counts <- valid
    distribution <- data.frame(n_cs_additive = integer(), n_cs_slider = integer(),
                               n_gene_tissues = integer())
  }
  count_ids <- region_key(counts)
  more <- counts$n_cs_slider > counts$n_cs_additive
  distribution$slider_more <- distribution$n_cs_slider > distribution$n_cs_additive
  distribution$count_pattern <- if (nrow(distribution))
    paste(distribution$n_cs_additive, distribution$n_cs_slider, sep = "_vs_") else character()

  # The count panel is authoritative even if extracting a CS posterior failed
  # in stage 01. Keep its lead for plotting and audit the unavailable lfsr.
  d <- delta$results
  if (!NROW(d)) d <- data.frame(gene = character(), tissue = character(), cs = character(),
    purity = numeric(), lead_snp = character(), lead_lfsr = numeric(), cs_lfsr = numeric())
  d$posterior_record <- rep(TRUE, nrow(d))
  if (anyDuplicated(cs_key(d))) stop("Duplicate Slider CS in delta summary.")
  if (NROW(agreement$cs)) {
    b <- agreement$cs[which(agreement$cs$model == "slider"), , drop = FALSE]
    if (anyDuplicated(cs_key(b))) stop("Duplicate Slider CS in agreement summary.")
    i <- match(cs_key(b), cs_key(d))
    found <- which(!is.na(i))
    if (!identical(as.character(b$lead_snp[found]), as.character(d$lead_snp[i[found]])) ||
        !identical(as.numeric(b$purity[found]), as.numeric(d$purity[i[found]])))
      stop("Lead SNPs or CS purities disagree between delta and agreement summaries.")
    if (anyNA(i)) {
      extra <- b[is.na(i), intersect(names(b), names(d)), drop = FALSE]
      extra$posterior_record <- FALSE
      extra$cs_lfsr <- extra$lead_lfsr <- NA_real_
      d <- sem_bind(list(d, extra))
    }
  }
  if (anyNA(d$lead_snp) || any(!nzchar(d$lead_snp)) || any(grepl(";", d$lead_snp, fixed = TRUE)))
    stop("Invalid Slider lead identifier.")
  d$purity_gt_05 <- is.finite(d$purity) & d$purity > 0.5
  d$cs_lfsr05 <- is.finite(d$cs_lfsr) & d$cs_lfsr < 0.05
  d$lead_lfsr05 <- is.finite(d$lead_lfsr) & d$lead_lfsr < 0.05
  d_ids <- region_key(d)
  qualifies <- d$cs_lfsr05 | d$lead_lfsr05 | d_ids %in% count_ids[more]
  cases <- unique(d[qualifies, c("gene", "tissue"), drop = FALSE])
  cases <- cases[order(cases$gene, cases$tissue), , drop = FALSE]
  rownames(cases) <- NULL
  n <- nrow(cases)
  cases$case_id <- seq_len(n)
  cases$method <- rep(method, n)
  ids <- region_key(cases)
  ci <- match(ids, count_ids)
  ri <- match(ids, region_ids)
  cases$agreement_status <- regions$status[ri]
  cases$agreement_status[is.na(ri)] <- "no_agreement_record"
  cases$sample_check <- regions$sample_check[ri]
  cases$n_cs_additive <- counts$n_cs_additive[ci]
  cases$slider_more <- !is.na(ci) & more[ci]
  if (!setequal(ids[cases$slider_more], count_ids[more]))
    stop("At least one Slider-more case would be missing from the plot index.")

  # The indexed filename is not derived from the gene symbol. Validate both
  # the saved file audit and the mapping used to read the original fits.
  files <- delta$files[which(delta$files$status == "included"), , drop = FALSE]
  cases$file <- files$file[match(cases$gene, files$gene)]
  gene_index <- s$gene_index
  gi <- match(cases$gene, gene_index$gene)
  if (anyDuplicated(files$gene) || anyNA(gi) || anyNA(cases$file) ||
      any(!cases$file %in% delta$metadata$files$file) ||
      !identical(as.character(cases$file), as.character(gene_index$file[gi])))
    stop("Selected gene/file mismatch between delta summary and saved gene index.")
  cases$slider_path <- if (n) file.path(s$results_dir, cases$file) else character()
  cases$baseline_path <- if (n) file.path(a$baseline_dir, paste0(cases$gene, ".rds")) else character()

  # One qualifying CS selects the region. Retain every sibling CS for the
  # stage 08 counts and expression adjustment. The per-CS flags below still
  # control which SNPs are highlighted and which rows go into selected_cs.csv.
  case_ids <- match(d_ids, ids)
  keep <- !is.na(case_ids)
  d <- d[keep, , drop = FALSE]
  d$method <- rep(method, nrow(d))
  d$case_id <- case_ids[keep]
  d <- d[order(d$case_id, d$cs), , drop = FALSE]
  rownames(d) <- NULL
  d$count_target <- d$purity_gt_05 & cases$slider_more[d$case_id]
  target_ids <- function(keep) {
    ans <- rep("", n)
    if (any(keep)) {
      groups <- split(d$lead_snp[keep], d$case_id[keep])
      ans[as.integer(names(groups))] <- vapply(groups, function(x)
        paste(unique(x), collapse = ";"), character(1))
    }
    ans
  }
  cases$n_cs_slider <- tabulate(d$case_id[d$purity_gt_05], n)
  mismatch <- which(!is.na(ci) & cases$n_cs_slider != counts$n_cs_slider[ci])
  if (length(mismatch)) {
    j <- mismatch[1L]
    stop("Selected high-purity CS counts disagree with the stage 08 count panel for ",
         length(mismatch), " region(s). First mismatch: ", method, " / ", cases$gene[j],
         " / ", cases$tissue[j], ", counted ", cases$n_cs_slider[j],
         ", expected ", counts$n_cs_slider[ci[j]], ".")
  }
  cases$count_pattern <- if (n) ifelse(is.na(ci), NA_character_,
    paste(cases$n_cs_additive, cases$n_cs_slider, sep = "_vs_")) else character()
  cases$n_cs_lfsr05 <- tabulate(d$case_id[d$cs_lfsr05], n)
  cases$n_lead_lfsr05 <- tabulate(d$case_id[d$lead_lfsr05], n)
  cases$cs_lfsr05 <- cases$n_cs_lfsr05 > 0L
  cases$lead_lfsr05 <- cases$n_lead_lfsr05 > 0L
  cases$count_targets <- target_ids(d$count_target)
  cases$cs_targets <- target_ids(d$cs_lfsr05)
  cases$lead_targets <- target_ids(d$lead_lfsr05)
  audit <- data.frame(method = method, n_agreement_rows = nrow(regions),
    n_comparable = nrow(valid), n_both_zero = sum(counts$n_cs_additive == 0 & counts$n_cs_slider == 0),
    n_high_purity_additive = sum(counts$n_cs_additive), n_high_purity_slider = sum(counts$n_cs_slider),
    n_slider_more = sum(more), n_regions_cs_lfsr05 = sum(cases$cs_lfsr05),
    n_regions_lead_lfsr05 = sum(cases$lead_lfsr05), n_cs_lfsr05 = sum(d$cs_lfsr05),
    n_lead_lfsr05 = sum(d$lead_lfsr05), n_selected_regions = n, n_noncomparable_selected = sum(is.na(ci)),
    n_selected_cs_without_delta = sum(!d$posterior_record),
    n_delta_errors = NROW(delta$errors), n_agreement_errors = NROW(agreement$errors))
  list(cases = cases, cs = d, distribution = distribution, audit = audit)
}
