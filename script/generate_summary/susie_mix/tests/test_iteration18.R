# Synthetic scan with real metadata validation, tissue QC, joins, checkpoints
# and reporting. Substitute a small in-memory genotype matrix for PLINK.
source("script/generate_summary/susie_mix/run_iteration18.R")
source("script/analysis/fit_mix_expression_plot_utils.R")
mix18_inputs <- function(datadir) NULL
fixture_snps <- paste0("chr1_", 10:12, "_A_C_b38_A")
prepare_fit_mix_gene_data <- function(...) {
  X <- cbind(A = rep(0:2, 20), B = rep(2:0, 20), C = rep(0:2, each = 20))
  colnames(X) <- fixture_snps
  rownames(X) <- paste0("id", 1:60)
  pheno <- data.frame(SMTS = "Tissue", SUBJID = rownames(X),
                      count = 1:60, total_read_count = 200, SEX = rep(0:1, 30))
  list(geno_all = X, geno_mix_all = recode_fit_mix_predictors(X), pheno_gene = pheno)
}

test_iteration <- function() {
  here <- getwd()
  root <- tempfile("mix-iteration-")
  dir.create(root)
  for (f in c("script/scan_tissue_attempt/em_utils.R",
              "script/generate_summary/susie_mix/mix_snp.R",
              "script/generate_summary/susie_mix/mix_tracks.R",
              "script/generate_summary/susie_mix/run_iteration18.R")) {
    to <- file.path(root, f)
    dir.create(dirname(to), recursive = TRUE, showWarnings = FALSE)
    stopifnot(file.copy(f, to))
  }
  setwd(root)
  track <- Sys.getenv("MIX_SNP_TRACK", "")
  on.exit({setwd(here); Sys.setenv(MIX_SNP_TRACK = track)})
  dir.create("results")
  d <- "results_em/iteration_018"
  dir.create(file.path(d, "results"), recursive = TRUE)
  dir.create(file.path(d, "completed"))
  manifest <- data.frame(chunk = 1:3, gene = c("PAIR", "INACTIVE", "ERROR"))
  write.csv(manifest, file.path(d, "manifest.csv"), row.names = FALSE)
  priors <- data.frame(iteration = 18L, tissue = "Tissue", pi_add = .8,
                       pi_rec = .05, pi_dom = .15)
  write.csv(priors, file.path(d, "priors.csv"), row.names = FALSE)
  write.csv(priors, "results_em/prior_history.csv", row.names = FALSE)
  snps <- fixture_snps
  add <- data.frame(predictor_index = 1:3, predictor_name = snps, snp = snps,
                    coding = "additive")
  coding <- rep(c("additive", "recessive", "dominant"), each = 3)
  mix <- data.frame(predictor_index = 1:9, predictor_name = paste(snps, coding, sep = "__"),
                    snp = rep(snps, 3), coding = coding)
  raw <- list(alpha = matrix(c(.47, .435, .049, .03, 0, 0, .016, 0, 0), 1),
              V = 1, converged = TRUE)
  base <- list(alpha = matrix(c(.97, .02, .01), 1), V = 1)
  for (i in manifest$chunk) {
    gene <- manifest$gene[i]
    raw$V <- base$V <- as.numeric(i == 1)
    old <- list(Tissue = list(susie_add = base, susie_mix = raw, susie_add_perm = base,
      susie_mix_perm = raw, add_predictor_map = add, mix_predictor_map = mix, n_ind = 60L))
    new <- list(Tissue = list(weighted_fit_mix = raw, mix_predictor_map = mix,
      mix_coding_prior = c(additive = .8, recessive = .05, dominant = .15), n_ind = 60L))
    if (i == 3) new <- list(error = "Synthetic failure")
    attr(new, "em_iteration") <- 18L
    saveRDS(old, file.path("results", paste0(gene, ".rds")))
    saveRDS(new, file.path(d, "results", paste0(gene, ".rds")))
    saveRDS(list(iteration = 18L, chunk = i, n_genes = 1L),
            file.path(d, "completed", sprintf("chunk_%03d.done", i)))
  }
  saved <- list.files(c("results", "results_em"), full.names = TRUE, recursive = TRUE)
  before <- tools::md5sum(saved)
  Sys.setenv(MIX_SNP_TRACK = "")
  stopifnot(mix18_main("pilot")$n_mix == 1)
  saveRDS(setNames(c(1, 0), snps[1:2]), "track.rds")
  Sys.setenv(MIX_SNP_TRACK = "track.rds")
  mix18_main(c("run", "1", "2"))
  stopifnot(inherits(try(mix18_main("combine"), silent = TRUE), "try-error"))
  mix18_main(c("run", "2", "2"))
  mix18_main("run")
  totals <- mix18_main("combine")
  stopifnot(totals$pairs == 2, totals$mix_overlapping == 1, totals$n_reference == 1,
            identical(before, tools::md5sum(saved)))
  path <- Sys.glob("summary/susie_mix/iteration_018_snp/*/tables")
  read <- function(key) read.csv(file.path(path, paste0(key, ".csv")))
  stopifnot(nrow(read("members")) == 2, read("overlaps")$jaccard == .5,
            read("exclusions")$gene == "ERROR", nrow(read("snps")) == 2,
            sum(read("pip_profile")$tested) == 12,
            sum(read("pip_profile")$measured) == 8,
            sum(read("pip_profile")$hits) == 4)
  cache <- "slider_fit_npmle_unimod/summaries/followup/enrichment"
  dir.create(cache, recursive = TRUE)
  writeLines(cache, file.path(cache, "latest_verified.txt"))
  write.csv(data.frame(annotation = c("segmental_duplication", "dnase_cluster_pooled",
    "phastcons_100way_element"), format = "bed", tissue = "*", missing = "zero",
    build = "GRCh38"), file.path(cache, "annotations.csv"), row.names = FALSE)
  for (ch in 1:22) {
    dir.create(file.path(cache, "tracks", ch), recursive = TRUE)
    for (k in 1:3) saveRDS(list(start = c(9L, 9L), end = c(9L+k, 10L)),
                          file.path(cache, "tracks", ch, paste0(k, ".rds")))
  }
  Sys.setenv(MIX_SNP_TRACK = "verified_bed")
  mix18_main("run")
  mix18_main("combine")
  path <- setdiff(Sys.glob("summary/susie_mix/iteration_018_snp/*/tables"), path)
  p <- read("pip_profile")
  stopifnot(nrow(p) == 42, all(tapply(p$tested, list(p$annotation, p$model), sum) == 6),
            all(sort(tapply(p$hits, list(p$annotation, p$model), sum)) == rep(c(2,4,6), each = 2)),
            identical(before, tools::md5sum(saved)))
  message("Iteration 18 synthetic scan passed.")
}
test_iteration()
