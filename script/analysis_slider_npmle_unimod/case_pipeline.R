#!/usr/bin/env Rscript
# Postprocessing only. On RCC use run_cases.sh submit from this directory.
# Stages: prepare -> extract (parallel by gene) -> render (by prior) -> verify.
case_methods <- c("npmle", "unimodal")
case_modules <- c("case_selection.R", "case_panels.R", "multitissue_examples.R")
case_runtime <- c("slider_em_utils.R", "agreement_plot_functions.R")

case_load <- function(project) {
  project <- normalizePath(project, winslash = "/", mustWork = TRUE)
  home <- file.path(project, "slider_fit_npmle_unimod")
  code <- file.path(project, "script", "analysis_slider_npmle_unimod")
  runtime <- file.path(home, "runtime")
  for (f in c(file.path(runtime, case_runtime), file.path(code, case_modules)))
    sys.source(f, envir = environment(case_load))
  out <- file.path(home, "summaries", "slider_case_studies")
  paths <- setNames(file.path(home, "summaries", case_methods), case_methods)
  plots <- setNames(file.path(paths, "vs_susie1.0", "plot"), case_methods)
  src <- c(file.path(home, "current", c("manifest.rds", "SCAN_COMPLETE.rds")),
           file.path(paths, "delta_summary.rds"),
           file.path(paths, "vs_susie1.0", "agreement_summary.rds"))
  code_files <- c(file.path(code, c(case_modules, "case_pipeline.R")),
                  file.path(runtime, c(case_runtime, "scan/fit_helpers.R", "scan/scan_core.R")))
  if (any(!file.exists(src))) stop("Missing completed input: ", src[!file.exists(src)][1L])
  list(home = home, out = out, plots = plots, paths = paths, cache = file.path(out, "cache"),
       plan = file.path(out, "cache", "plan.rds"), src = src, code = code_files)
}

case_stamp <- function(paths) {
  fi <- file.info(paths)
  data.frame(path = unname(paths), size = fi$size, modified = as.numeric(fi$mtime),
             stringsAsFactors = FALSE, row.names = NULL)
}
case_signature <- function(p) list(schema = 1L, input = case_stamp(p$src),
                                   scripts = tools::md5sum(p$code))
case_check <- function(p, plan) {
  if (!identical(plan$signature, case_signature(p))) stop("Input or script changed. Run prepare again.")
}

case_books <- function(cases) {
  # One page per region within a selection, even when several CSs qualify.
  make <- function(take, folder, criterion, focus) {
    d <- cases[which(take), c("case_id","gene","tissue"), drop = FALSE]
    if (!nrow(d)) return(NULL)
    d$folder <- rep_len(folder, nrow(cases))[which(take)]
    d$criterion <- rep_len(criterion, nrow(cases))[which(take)]
    d$focus <- focus[which(take)]
    d
  }
  d <- do.call(rbind, list(
    make(cases$slider_more, file.path("slider_more_cs", cases$count_pattern),
         sprintf("SuSiE 1.0 vs Slider: %s vs %s credible sets with minimum |r| > 0.50",
                 cases$n_cs_additive, cases$n_cs_slider), cases$count_targets),
    make(cases$cs_lfsr05, "slider_cs_lfsr_lt_0.05",
         "Slider CS-level delta lfsr < 0.05, any CS purity", cases$cs_targets),
    make(cases$lead_lfsr05, "slider_lead_lfsr_lt_0.05",
         "Slider lead SNP delta lfsr < 0.05, any CS purity", cases$lead_targets)))
  if (is.null(d)) return(data.frame(case_id = integer(), gene = character(), tissue = character(),
    folder = character(), criterion = character(), focus = character(), pdf = character(), page = integer()))
  d <- d[order(d$gene, d$tissue, d$folder, method = "radix"), , drop = FALSE]
  stopifnot(!anyDuplicated(d[c("case_id","folder")]))
  ordinal <- ave(seq_len(nrow(d)), d$folder, FUN = seq_along) - 1L
  d$pdf <- file.path(d$folder, sprintf("cases_%03d.pdf", 1L + ordinal %/% 100L))
  d$page <- 1L + ordinal %% 100L
  rownames(d) <- NULL
  d
}

case_prepare <- function(p) {
  sig <- case_signature(p)
  manifest <- readRDS(p$src[1])
  gate <- readRDS(p$src[2])
  stopifnot(isTRUE(gate$complete), nzchar(manifest$run_id),
            identical(gate$run_id, manifest$run_id), gate$n_genes == nrow(manifest$genes))
  methods <- list()
  genes <- character()
  for (m in case_methods) {
    message("Reading saved delta and agreement summaries for ", m)
    delta <- readRDS(file.path(p$paths[[m]], "delta_summary.rds"))
    agr <- readRDS(file.path(p$paths[[m]], "vs_susie1.0", "agreement_summary.rds"))
    s <- delta$metadata$settings
    stopifnot(isTRUE(delta$metadata$progress$complete), isTRUE(agr$metadata$progress$complete),
              identical(delta$metadata$files, agr$metadata$source_summary$files),
              identical(s$results_root, file.path(p$home, "current", m)),
              identical(s$results_dir, file.path(s$results_root,"iteration_001","results")),
              identical(agr$metadata$settings$results_dir, s$results_dir),
              identical(agr$metadata$settings$baseline_dir, s$baseline_dir),
              setequal(s$gene_index$gene, manifest$genes$gene))
    a <- cs_select_cases(delta, agr, m)
    targets <- mt_plan(agr$cs, purity = .5, delta_cs = delta$results)
    pages <- case_books(a$cases)
    genes <- union(genes, c(a$cases$gene, targets$gene))
    message(m, " / more CSs: ", sum(a$cases$slider_more), " regions, CS lfsr: ",
            sum(a$cases$cs_lfsr05), ", lead lfsr: ", sum(a$cases$lead_lfsr05),
            ", multi-tissue genes to inspect: ", length(unique(targets$gene)))
    folder <- p$plots[[m]]
    sem_write(a$cases, file.path(folder, "slider_case_index.csv"))
    sem_write(a$cs, file.path(folder, "slider_case_credible_sets.csv"))
    sem_write(a$distribution, file.path(folder, "slider_more_cs", "count_matrix.csv"))
    sem_write(a$audit, file.path(folder, "slider_selection_audit.csv"))
    for (kind in c("cs","lead")) {
      include <- a$cs[[paste0(kind, "_lfsr05")]]
      sem_write(a$cs[which(include), , drop = FALSE],
        file.path(folder, paste0("slider_", kind, "_lfsr_lt_0.05"), "selected_cs.csv"))
    }
    methods[[m]] <- list(s = s, cases = a$cases, pages = pages, targets = targets,
                         files = delta$metadata$files, n_agreement_errors = NROW(agr$errors),
                         n_delta_errors = NROW(delta$errors))
    rm(delta, agr, a)
    gc(FALSE)
  }
  genes <- sort(unique(genes), method = "radix")
  if (anyNA(genes) || !all(genes %in% manifest$genes$gene)) stop("Unknown gene in selection.")
  blocks <- split(genes, ceiling(seq_along(genes) / 40L))
  plan <- list(signature = sig, run_id = manifest$run_id, methods = methods, blocks = blocks)
  case_check(p, plan)
  sem_save(plan, p$plan)
  message("Prepared ", length(blocks), " blocks for ", length(genes), " distinct genes.")
}

case_block_path <- function(p, b) file.path(p$cache, sprintf("block_%04d.rds", b))
case_subsets <- function(plan, genes) {
  lapply(plan$methods, function(z) {
    a <- z$cases[z$cases$gene %in% genes, , drop = FALSE]
    t <- z$targets[z$targets$gene %in% genes, , drop = FALSE]
    needed <- unique(c(a$gene, t$gene))
    fn <- z$s$gene_index$file[match(needed, z$s$gene_index$gene)]
    snap <- z$files[match(fn, z$files$file), , drop = FALSE]
    rownames(snap) <- NULL
    if (anyNA(snap$file)) stop("Gene missing from saved fit snapshot.")
    if (length(fn)) sem_assert_snapshot(list(files = snap), z$s)
    list(cases = a, targets = t, paths = if (length(fn)) setNames(file.path(z$s$results_dir, fn), needed) else character())
  })
}
case_block_key <- function(plan, genes, subsets) {
  paths <- unique(unlist(lapply(subsets, function(z) c(unname(z$paths), z$cases$baseline_path)),
                         use.names = FALSE))
  list(signature = plan$signature, genes = genes, fits = case_stamp(paths))
}
case_baseline <- function(path) {
  if (length(path) != 1L || is.na(path) || !file.exists(path)) return(NULL)
  tryCatch(readRDS(path), error = function(e) NULL)
}

case_extract <- function(p, plan, worker, workers) {
  stopifnot(worker >= 1L, worker <= workers)
  shared <- NULL
  for (b in seq_along(plan$blocks)) {
    if ((b - 1L) %% workers + 1L != worker) next
    genes <- plan$blocks[[b]]
    sub <- case_subsets(plan, genes)
    key <- case_block_key(plan, genes, sub)
    path <- case_block_path(p, b)
    if (file.exists(path)) {
      old <- tryCatch(readRDS(path), error = function(e) NULL)
      reusable <- identical(old$key, key) && isTRUE(old$complete)
      rm(old)
      if (reusable) {
        message("Reusing block ", b, "/", length(plan$blocks))
        next
      }
    }
    message("Extracting block ", b, "/", length(plan$blocks), " (", length(genes), " genes)")
    output <- lapply(sub, function(z) list(cases = list(), members = list(), errors = list()))
    case_genes <- unique(unlist(lapply(sub, function(z) z$cases$gene), use.names = FALSE))
    if (length(case_genes) && is.null(shared)) shared <- cp_load_inputs(p$home)
    for (gene in genes) {
      baseline <- geno <- NULL
      if (gene %in% case_genes) {
        baseline <- case_baseline(file.path(plan$methods[[1]]$s$baseline_dir, paste0(gene, ".rds")))
        geno <- tryCatch(cp_gene_inputs(shared, gene, scratch = tempdir()), error = identity)
      }
      for (m in case_methods) {
        z <- sub[[m]]
        if (!gene %in% names(z$paths)) next
        g <- tryCatch(sem_read_gene(z$paths[[gene]], plan$methods[[m]]$s), error = identity)
        targets <- z$targets[z$targets$gene == gene, , drop = FALSE]
        if (nrow(targets)) {
          mt <- tryCatch({
            if (inherits(g, "error")) stop(g)
            mt_extract(gene, g, targets, purity = .5)
          }, error = identity)
          if (inherits(mt, "error")) output[[m]]$errors[[gene]] <-
            data.frame(gene = gene, message = conditionMessage(mt))
          else output[[m]]$members[[gene]] <- mt
        }
        d <- z$cases[z$cases$gene == gene, , drop = FALSE]
        for (i in seq_len(nrow(d))) {
          t <- d$tissue[i]
          a <- tryCatch({
            if (inherits(g, "error")) stop(g)
            comparable <- isTRUE(d$agreement_status[i] == "comparable")
            add <- if (comparable) baseline[[t]] else NULL
            x <- cp_build_case(g[[t]], add, geno, gene, t, m)
            if (!isTRUE(x$n_slider == d$n_cs_slider[i]) ||
                (comparable && !is.null(x$additive) && !isTRUE(x$n_additive == d$n_cs_additive[i])))
              stop("Fit CS counts differ from the saved count matrix.")
            if (comparable && is.null(x$additive) && x$status == "ok") x$status <- "missing_baseline"
            x
          }, error = function(e) list(gene = gene, tissue = t, method = m,
                                       status = "error", message = conditionMessage(e)))
          output[[m]]$cases[[as.character(d$case_id[i])]] <- a
        }
        rm(g)
      }
    }
    ok <- TRUE
    for (m in case_methods) {
      z <- output[[m]]
      z$members <- if (length(z$members)) do.call(rbind, z$members) else mt_empty()
      z$errors <- if (length(z$errors)) do.call(rbind, z$errors) else data.frame(gene=character(),message=character())
      ok <- ok && !nrow(z$errors) && all(vapply(z$cases, function(x) isTRUE(x$status == "ok"), logical(1)))
      output[[m]] <- z
    }
    if (!identical(key, case_block_key(plan, genes, sub))) stop("An input changed during extraction.")
    sem_save(list(key = key, complete = ok, output = output), path)
    message("Saved block ", b, "/", length(plan$blocks), if (!ok) " with exceptions" else "")
    rm(output, z)
    gc(FALSE)
  }
  case_check(p, plan)
  message("Extraction worker ", worker, " finished.")
}

# Read each cache block once per prior. Keep one open device per count pattern
# and close each volume after its final page, including the short last volume.
case_render <- function(p, plan, m) {
  stopifnot(m %in% case_methods)
  d <- plan$methods[[m]]
  pages <- d$pages
  folder <- p$plots[[m]]
  multi <- file.path(folder, "multi_tissue_slider")
  sizes <- table(pages$pdf)
  by_gene <- split(seq_len(nrow(pages)), pages$gene)
  pages$status <- pages$message <- rep(NA_character_, nrow(pages))
  pages$baseline_available <- pages$fit_converged <- rep(NA, nrow(pages))
  active <- list()
  on.exit(for (v in active) {
    if (v$id %in% dev.list()) dev.off(v$id)
    if (file.exists(v$tmp)) unlink(v$tmp)
  }, add = TRUE)
  members <- errors <- list()
  for (b in seq_along(plan$blocks)) {
    genes <- plan$blocks[[b]]
    record <- readRDS(case_block_path(p, b))
    if (!identical(record$key, case_block_key(plan, genes, case_subsets(plan, genes))))
      stop("Outdated cache block ", b, ". Submit again to refresh changed blocks.")
    z <- record$output[[m]]
    if (nrow(z$members)) members[[length(members) + 1L]] <- z$members
    if (nrow(z$errors)) errors[[length(errors) + 1L]] <- z$errors
    for (gene in genes) for (i in by_gene[[gene]]) {
      x <- z$cases[[as.character(pages$case_id[i])]]
      stopifnot(identical(x$method, m), identical(x$gene, gene), identical(x$tissue, pages$tissue[i]))
      f <- pages$pdf[i]
      path <- file.path(folder, f)
      if (pages$page[i] == 1L) {
        dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
        temp <- tempfile(".case_", tmpdir = dirname(path))
        pdf(temp, width = 12, height = 11, onefile = TRUE, bg = "white",
            useDingbats = FALSE, title = paste("Slider", m, pages$criterion[i]))
        active[[f]] <- list(id = dev.cur(), tmp = temp, page = 0L)
      }
      v <- active[[f]]
      stopifnot(!is.null(v), v$page + 1L == pages$page[i])
      dev.set(v$id)
      if (x$status == "error") {
        # Preserve the PDF page map while making the failure explicit.
        plot.new()
        title(main = paste(gene, pages$tissue[i], m))
        text(.5, .55, "Plot unavailable. See slider_page_index.csv.", font = 2)
        text(.5, .43, paste(strwrap(substr(x$message, 1, 400), width = 85), collapse = "\n"))
      } else {
        focus <- strsplit(pages$focus[i], ";", fixed = TRUE)[[1L]]
        stopifnot(length(focus) > 0L, all(focus %in% x$leads$lead_snp))
        cp_draw_case(x, pages$criterion[i], focus)
      }
      pages$status[i] <- x$status
      pages$message[i] <- x$message
      pages$baseline_available[i] <- !is.null(x$additive)
      pages$fit_converged[i] <- isTRUE(x$converged)
      active[[f]]$page <- pages$page[i]
      if (pages$page[i] == sizes[[f]]) {
        dev.off(v$id)
        if (!isTRUE(file.size(v$tmp) > 0) || !file.rename(v$tmp, path)) stop("Cannot publish ", path)
        active[[f]] <- NULL
      }
    }
    if (b %% 5L == 0L || b == length(plan$blocks))
      message(m, " / rendered block ", b, "/", length(plan$blocks))
    rm(record, z)
  }
  stopifnot(!length(active), !anyNA(pages$status))
  for (f in unique(pages$folder))
    sem_write(pages[pages$folder == f, , drop = FALSE], file.path(folder, f, "pages.csv"))
  sem_write(pages, file.path(folder, "slider_page_index.csv"))
  exceptions <- if (length(errors)) do.call(rbind, errors) else data.frame(gene=character(),message=character())
  sem_write(exceptions, file.path(multi, "extraction_errors.csv"))
  mt <- mt_report(if (length(members)) do.call(rbind, members) else mt_empty(), m, multi)
  # Link the selected tissues to the corresponding expression pages when the
  # qualifying SNP is a lead. A non-lead can qualify without a lead page.
  y <- mt$rows
  y$profile_page <- mt$ranked$profile_page[match(y$rank, mt$ranked$rank)]
  lead <- pages[pages$folder == "slider_lead_lfsr_lt_0.05", , drop = FALSE]
  j <- match(paste(y$gene, y$tissue), paste(lead$gene, lead$tissue))
  linked <- which(y$lead & !is.na(j))
  y$case_pdf <- rep(NA_character_, nrow(y))
  y$case_page <- rep(NA_integer_, nrow(y))
  if (length(linked)) {
    found <- vapply(linked, function(i) y$snp[i] %in% strsplit(lead$focus[j[i]], ";", fixed = TRUE)[[1L]], logical(1))
    linked <- linked[found]
    y$case_pdf[linked] <- lead$pdf[j[linked]]
    y$case_page[linked] <- lead$page[j[linked]]
  }
  sem_write(y, file.path(multi, "candidate_tissues.csv"))
  case_check(p, plan)
  report <- data.frame(method=m, regions=nrow(d$cases), more_cs=sum(d$cases$slider_more),
    cs_lfsr=sum(d$cases$cs_lfsr05), lead_lfsr=sum(d$cases$lead_lfsr05),
    pages=nrow(pages), pdf_volumes=length(sizes), complete_pages=sum(pages$status == "ok"),
    pip_only=sum(pages$status == "pip_only"), errors=sum(pages$status == "error"),
    missing_expected_baseline=sum(pages$status == "missing_baseline"),
    baseline_unavailable_pages=sum(!pages$baseline_available),
    multi_tissue_errors=nrow(exceptions), candidates=nrow(mt$ranked),
    repeated_high_pip_leads=sum(mt$ranked$strong_example),
    upstream_delta_errors=d$n_delta_errors, upstream_agreement_errors=d$n_agreement_errors)
  sem_save(list(signature = plan$signature, report = report, hits = y),
           file.path(p$cache, paste0(m, "_published.rds")))
  print(report, row.names = FALSE)
  message("Finished ", m, ". Inspect slider_page_index.csv for exceptions.")
}

case_joint <- function(x, y, out) {
  # Use a tissue only when the same gene-SNP identity qualifies in both priors.
  fields <- c("gene","snp","tissue","rank","profile_page","pip","delta_mean","lfsr","direction",
              "strong_lead","lead","converged","case_pdf","case_page","n0","n1","n2")
  both <- merge(x[fields], y[fields], by = fields[1:3], suffixes = c("_npmle","_unimodal"))
  both$two_high_pip_leads <- both$strong_lead_npmle & both$strong_lead_unimodal
  both$sign_agreement <- both$direction_npmle == both$direction_unimodal
  sem_write(both, file.path(out, "both_priors_tissues.csv"))
  group <- split(seq_len(nrow(both)), paste(both$gene, both$snp, sep="\r"))
  group <- group[lengths(group) >= 2L]
  ranked <- data.frame(gene=character(), snp=character(), shared_tissues=integer(),
    shared_high_pip_leads=integer(), matching_signs=integer(), rank_npmle=integer(),
    rank_unimodal=integer(), page_npmle=integer(), page_unimodal=integer(),
    minimum_pip=numeric(), maximum_lfsr=numeric(), tissues=character())
  if (length(group)) {
    ranked <- do.call(rbind, lapply(group, function(i) {
      a <- both[i, , drop = FALSE]
      data.frame(gene=a$gene[1], snp=a$snp[1], shared_tissues=nrow(a),
        shared_high_pip_leads=sum(a$two_high_pip_leads), matching_signs=sum(a$sign_agreement),
        rank_npmle=a$rank_npmle[1], rank_unimodal=a$rank_unimodal[1],
        page_npmle=a$profile_page_npmle[1], page_unimodal=a$profile_page_unimodal[1],
        minimum_pip=min(a$pip_npmle, a$pip_unimodal), maximum_lfsr=max(a$lfsr_npmle, a$lfsr_unimodal),
        tissues=paste(a$tissue,collapse=";"))
    }))
    ranked <- ranked[order(-ranked$shared_high_pip_leads, -ranked$shared_tissues,
                           -ranked$matching_signs, -ranked$minimum_pip, ranked$maximum_lfsr,
                           ranked$gene, ranked$snp), , drop = FALSE]
  }
  sem_write(ranked, file.path(out, "both_priors_ranked.csv"))
  message(nrow(ranked), " gene-SNP pairs qualify in the same two or more tissues under both priors.")
}

case_verify <- function(p, plan) {
  pubs <- lapply(case_methods, function(m) {
    z <- readRDS(file.path(p$cache, paste0(m,"_published.rds")))
    stopifnot(identical(plan$signature, z$signature))
    folder <- p$plots[[m]]
    files <- file.path(folder, c(unique(plan$methods[[m]]$pages$pdf),
      "slider_page_index.csv", "multi_tissue_slider/tissue_profiles.pdf",
      "multi_tissue_slider/ranked_candidates.csv", "multi_tissue_slider/candidate_tissues.csv"))
    stopifnot(all(file.exists(files)), all(file.size(files) > 0),
              z$report$pages == nrow(plan$methods[[m]]$pages))
    z
  })
  case_joint(pubs[[1]]$hits, pubs[[2]]$hits, p$out)
  report <- do.call(rbind, lapply(pubs, "[[", "report"))
  sem_write(report, file.path(p$out, "run_summary.csv"))
  print(report, row.names = FALSE)
  if (any(report$pages != report$complete_pages | report$multi_tissue_errors > 0L))
    stop("Partial outputs. Check slider_page_index.csv and multi_tissue_slider/extraction_errors.csv. Resubmit after resolving the cause.")
  message("Finished both methods. See ", file.path(p$out, "run_summary.csv"))
}

case_run <- function(project, action, worker = "1", workers = "1") {
  p <- case_load(project)
  if (action == "prepare") return(case_prepare(p))
  plan <- readRDS(p$plan)
  case_check(p, plan)
  switch(action,
    extract = case_extract(p, plan, as.integer(worker), as.integer(workers)),
    render = case_render(p, plan, case_methods[as.integer(worker)]),
    verify = case_verify(p, plan),
    stop("Expected prepare, extract, render or verify."))
}
if (sys.nframe() == 0L) do.call(case_run, as.list(commandArgs(TRUE)))
