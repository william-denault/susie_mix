#!/usr/bin/env Rscript
# Generate synthetic checkpoints in R's temporary directory and run the original
# pipeline. Output is for exercising the report, never scientific inference.
# From the project root, pass a new directory ending in /enrichment.
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 1L || basename(args[1L]) != "enrichment" || file.exists(args[1L]))
  stop("Provide a new <test folder>/enrichment directory.")
dir.create(args[1L], recursive = TRUE)
out <- normalizePath(args[1L], winslash = "/", mustWork = TRUE)
writeLines("Synthetic plot test only. No study results.", file.path(out, "SYNTHETIC.txt"))
Sys.setenv(FU_OUT = dirname(out), FU_INPUT = "input", FU_METHODS = "both",
           FU_MPRA = "1", FU_BOOTSTRAP = "100", FU_ANNOTATION_MASS = "0.8")
source("script/analysis_slider_npmle_unimod/followup.R")
set.seed(7109)

# Simulate 29 tissues and separated genomic loci with both shared and extra
# components. Include broad and near-singleton signals, changes in lead, and
# several lower purity signals that disappear after the second matching pass.
tissues <- c("Blood", "Liver", "Adipose Tissue", "Adrenal Gland", "Bladder",
             "Blood Vessel", "Brain", "Breast", "Cervix Uteri", "Colon",
             "Esophagus", "Fallopian Tube", "Heart", "Kidney", "Lung", "Muscle",
             "Nerve", "Ovary", "Pancreas", "Pituitary", "Prostate", "Salivary Gland",
             "Skin", "Small Intestine", "Spleen", "Stomach", "Testis", "Thyroid", "Uterus")
genes <- data.frame(index = 1:21, gene = sprintf("TEST%02d", 1:21),
                    chromosome = "1", tss = 2000000L * (1:21))
pos <- function(g) genes$tss[g] + 1:72
ids <- function(g) paste0("chr1_", pos(g), "_A_C_b38")

make_fit <- function(g, j, method) {
  slider <- method != "additive"
  kind <- (g + j * 3L) %% 11L
  new <- kind == 0L
  lost <- kind == 1L
  split <- kind == 2L
  extra <- kind %in% 2:5
  variant <- (j * 5L + g) %% 12L + 1L
  first <- variant + 0:2
  changed <- slider && (g + j + (method == "unimodal")) %% 3L == 0L
  if (changed) first <- first[c(2, 1, 3)]
  second <- if (split) c(first[3], 21L, 22L) else 20L + variant + 0:2
  cs <- if (slider && extra) list(L1 = first, L2 = second) else list(L1 = first)
  empty <- (new && !slider) || (lost && slider)
  strength <- c(.43, .58, .73, .94, 1)[1 + (g + j) %% 5L]
  if (strength < 1) strength <- strength + c(additive = 0, npmle = .025, unimodal = -.015)[method]
  prob <- function(v) {
    p <- rep(0, 72)
    p[v] <- c(strength, (1 - strength) * c(.60, .35))
    p[40:44] <- (1 - strength) * .01
    p
  }
  alpha <- do.call(rbind, lapply(cs, prob))
  colnames(alpha) <- paste0(ids(g), "_C")
  if (empty) alpha[] <- 1 / ncol(alpha)
  purity <- if ((g + 2 * j) %% 7L == 0L) .42 else .92
  sets <- if (empty) list(cs = NULL) else list(cs = cs, cs_index = seq_along(cs),
          purity = data.frame(min.abs.corr = rep(purity, length(cs))))
  fit <- list(alpha = alpha, pip = 1 - apply(1 - alpha, 2L, prod), sets = sets,
              lbf_variable = log(pmax(alpha, 1e-100) * ncol(alpha)) + 30,
              lbf = rep(30, nrow(alpha)), pi = rep(1 / ncol(alpha), ncol(alpha)),
              converged = TRUE)
  if (!slider) return(list(susie_add = fit, n_ind = 200L))
  fit$delta_method <- "fixed discrete prior"
  fit$log_bf_type <- "beta integrated analytically; delta averaged over fixed prior"
  list(fit_slide_prior = fit, status = "ok", snps = colnames(alpha), n = 200L)
}

make_tracks <- function() {
  positions <- unlist(lapply(genes$index, pos))
  variants <- unlist(lapply(genes$index, ids))
  variable <- rep(1:72, nrow(genes))
  tracks <- c("dnase_cluster_pooled", "phastcons_100way_element", "segmental_duplication")
  beds <- paste0(tracks, ".bed")
  for (i in seq_along(tracks)) {
    p <- c(.16, .09, .11)[i] + (variable <= 14) * c(.28, .15, -.06)[i] +
      (variable %in% 21:34) * c(.36, .05, .16)[i]
    chosen <- positions[runif(length(p)) < p]
    writeLines(paste("chr1", chosen - 1L, chosen, sep = "\t"), file.path("input", beds[i]))
  }
  fu_csv(data.frame(annotation = tracks, tissue = "*", format = "bed", path = beds,
                    missing = "zero", build = "GRCh38"), "input/annotations.csv")

  # Some assayed sites lack full coverage, a typical source of absent intervals.
  assay <- c("mpra_k562_tier1", "mpra_k562_tier12", "mpra_hepg2_tier1", "mpra_hepg2_tier12")
  for (cell in 1:2) {
    keep <- runif(length(variants)) < c(.58, .34)[cell]
    tier <- runif(sum(keep)) / ifelse(variable[keep] <= 14L, 3, 1)
    for (i in 1:2) {
      values <- data.frame(snp = variants[keep], value = as.integer(tier < c(.025, .08)[i]))
      fu_csv(values, file.path("input", paste0(assay[(cell - 1L) * 2L + i], ".csv")))
    }
  }
  fu_csv(data.frame(annotation = assay, tissue = rep(c("Blood", "Liver"), each = 2L),
                    format = "variants", path = paste0(assay, ".csv"), missing = "unknown",
                    build = "GRCh38"), "input/mpra_annotations.csv")
}

run_fixture <- function() {
  sandbox <- tempfile("synthetic-enrichment-")
  dir.create(sandbox)
  for (src in c(fu_scripts, file.path(fu_code, "followup.R"))) {
    dest <- file.path(sandbox, src)
    dir.create(dirname(dest), recursive = TRUE, showWarnings = FALSE)
    stopifnot(file.copy(src, dest))
  }
  original <- setwd(sandbox)
  on.exit(setwd(original), add = TRUE)
  current <- file.path(fu_home, "current")
  sem_save(list(genes = genes, tissues = tissues, run_id = "synthetic"),
           file.path(current, "manifest.rds"))
  sem_save(list(complete = TRUE, run_id = "synthetic", n_genes = nrow(genes)),
           file.path(current, "SCAN_COMPLETE.rds"))
  for (g in genes$index) {
    models <- function(method) setNames(lapply(seq_along(tissues), function(j) make_fit(g, j, method)), tissues)
    sem_save(models("additive"), file.path("results", paste0(genes$gene[g], ".rds")))
    for (method in fu_methods) {
      cp <- list(complete = TRUE, index = g, gene = genes$gene[g], method = method,
                 iteration = 1L, tissues = models(method))
      sem_save(cp, file.path(current, method, "iteration_001/results", sprintf("gene_%06d.rds", g)))
    }
  }
  dir.create("input")
  make_tracks()
  fu_main(c("enrichment", "run"))
  run <- readLines(file.path(out, "latest_verified.txt"), n = 1L)
  file.copy(file.path(out, "SYNTHETIC.txt"), run)
  stopifnot(file.exists(file.path(run, "all_reported", "mpra_hit_rates.csv")),
            all(file.exists(file.path(run, fu_scopes, "enrichment_contrasts.csv"))))
  message("Synthetic report test input written to ", out)
}

run_fixture()
