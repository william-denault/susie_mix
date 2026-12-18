# Full pipeline, using a temporary project with the native indexed checkpoint layout.
Sys.setenv(FU_METHODS = "both", FU_GWAS_DIR = "input", FU_MPRA = "auto")
source("script/analysis_slider_npmle_unimod/followup.R")

run_fixture <- function() {
  orig <- getwd()
  dest <- tempfile("followup-")
  dir.create(dest)
  for (src in c(fu_scripts, file.path(fu_code, "followup.R"))) {
    target <- file.path(dest, src)
    dir.create(dirname(target), recursive = TRUE, showWarnings = FALSE)
    stopifnot(file.copy(src, target))
  }
  setwd(dest)
  on.exit(setwd(orig), add = TRUE)
  Sys.setenv(FU_INPUT = "input", FU_OUT = "out", FU_BOOTSTRAP = "50", FU_MIN_SNPS = "4")
  dir.create("input")
  current <- file.path(fu_home, "current")
  genes <- data.frame(index = 1:3, gene = c("ERAP2","GENE2","GENE3"),
                      chromosome = c(1,1,2), tss = c(103,2000103,105))
  m <- list(genes = genes, tissues = c("Blood","Liver"), run_id = "t")
  sem_save(m, file.path(current, "manifest.rds"))
  sem_save(list(complete = TRUE, run_id = "t", n_genes = 3), file.path(current, "SCAN_COMPLETE.rds"))
  for (i in 1:3) {
    ids <- paste0("chr", genes$chromosome[i], "_", 101:105, "_G_A_b38")
    make <- function(slider, empty = FALSE) {
      alpha <- matrix(if (slider) c(.1,.85,.02,.02,.01) else c(.85,.1,.02,.02,.01), nrow = 1)
      colnames(alpha) <- paste0(ids, "_A")
      fit <- list(alpha = alpha, pip = as.vector(alpha), lbf_variable = log(alpha*5) + 30, lbf = 30,
        pi = rep(.2,5), converged = TRUE,
        sets = if (empty) list(cs = NULL) else list(cs = list(L1 = 1:2), cs_index = 1L,
          purity = data.frame(min.abs.corr = if (i == 2L && !slider) .5 else .9)))
      if (!slider) return(list(susie_add = fit, n_ind = 4L))
      fit$delta_method <- "fixed discrete prior"
      fit$log_bf_type <- "beta integrated analytically; delta averaged over fixed prior"
      list(fit_slide_prior = fit, status = "ok", snps = colnames(alpha), n = 4L)
    }
    if (i != 3L) sem_save(list(Blood = make(FALSE), Liver = make(FALSE, TRUE)),
                            file.path("results", paste0(genes$gene[i], ".rds")))
    for (method in fu_methods) {
      cp <- list(complete = TRUE, gene = genes$gene[i], index = i, method = method, iteration = 1L,
                 tissues = list(Blood = make(TRUE), Liver = make(TRUE, TRUE)))
      path <- file.path(current, method, "iteration_001/results", sprintf("gene_%06d.rds", i))
      sem_save(cp, path)
      sem_save(list(complete = TRUE, run_id = m$run_id, method = method, index = i, gene = genes$gene[i],
                    size = file.info(path)$size, mtime = as.numeric(file.info(path)$mtime)),
               file.path(current, method, "receipts", basename(path)))
    }
  }
  writeLines(c("chr1\t101\t102","chr1\t103\t105","chr1\t103\t104"), "input/peaks.bed")
  writeLines(c("chr1\t100\t101\t-3.5","chr1\t101\t105\t0.5"), "input/cons.bedgraph")
  writeLines(c("snp,gene,value","chr1_101_G_A_b38,ERAP2,0","chr1_102_G_A_b38,ERAP2,1",
               "chr1_102_G_A_b38,GENE2,0"), "input/assay.csv")
  writeLines(c("annotation,tissue,path,format,missing,build",
    "access,*,peaks.bed,bed,zero,GRCh38", "cons,*,cons.bedgraph,bedgraph,unknown,GRCh38",
    "assay,Blood,assay.csv,variants,unknown,GRCh38"), "input/annotations.csv")
  writeLines(c("gene,trait,format,path,build","ERAP2,crohn,long,crohn.csv,GRCh38",
               "ERAP2,legacy,em_susie,legacy.rds,GRCh38"), "input/gwas.csv")
  snps <- paste0("chr1_", 101:105, "_G_A_b38")
  bf <- c(35,35,0,0,0)
  fu_csv(data.frame(signal = "S1", snp = snps, lbf = bf), "input/crohn.csv")
  mat <- matrix(bf, 1, dimnames = list(NULL, paste0("1:", 101:105, ":A:G")))
  saveRDS(list(lbf = mat, analysis = "GWAS_SuSiE_RSS", components = 3L), "input/legacy.rds")
  fu_main(c("both","prepare"))
  p <- readRDS("out/both/plan.rds")
  stopifnot(length(p$blocks) == 2L)
  fu_main(c("both","extract","2","2"))
  stopifnot(inherits(try(fu_main(c("both","summarize","1")), silent = TRUE), "try-error"))
  fu_main(c("both","extract","1","2"))
  stamp <- fu_stamp(fu_block_path(p, 1, 1))
  fu_main(c("both","run"))
  stopifnot(identical(stamp, fu_stamp(stamp$path)), identical(readLines("out/both/latest_verified.txt"), p$dir))
  read <- function(name, scope = 1) data.table::fread(file.path(p$dir, fu_scopes[scope], paste0(name, ".csv")))
  a <- read("enrichment_pairs")
  h <- read("signals", 2)
  b <- read("coloc_switches")
  j <- read("switch_annotations")
  pc <- read("pip_contrasts")
  check <- pc[method == "npmle" & tissue == "All tissues" & annotation == "access"]
  stopifnot(sum(check$tested_slider) == 20L, sum(check$tested_additive) == 20L,
            sum(check$hits_slider) == 12L, sum(check$hits_additive) == 12L,
            nrow(check) == 7, !("cons" %in% pc$annotation),
            file.exists(file.path(p$dir, fu_scopes[1], "primary_npmle_vs_susie1.0/pip_contrasts.csv")),
            file.exists(file.path(p$dir, fu_scopes[1], "sensitivity_unimodal_vs_susie1.0/coloc_summary.csv")))
  stopifnot(nrow(a) == 12, all(abs(a[annotation == "access"]$delta_A - .75) < 1e-8),
    all(is.na(a[annotation == "assay"]$delta_A)),
    all(abs(a[annotation == "cons"]$delta_A - 3) < 1e-8),
    nrow(h[class == "new"]) == 2, nrow(h[class == "unpaired"]) == 2,
    nrow(b[comparison == "matched"]) == 4, all(b$supported_switch),
    all(b$slider_top_snp == snps[2]), all(b$additive_top_snp == snps[1]),
    all(j[annotation == "assay"]$delta_annotation == 1), nrow(j) == 24)
  fu_main(c("enrichment","run"))
  fu_main(c("coloc","run"))
  Sys.setenv(FU_METHODS = "npmle")
  writeLines(c("snp,value","chr1_101_G_A_b38,0","chr1_102_G_A_b38,1"),"input/k562.csv")
  writeLines(c("annotation,tissue,path,format,missing,build",
    "mpra_k562_tier12,Blood,k562.csv,variants,unknown,GRCh38"),"input/mpra_annotations.csv")
  source(file.path(fu_code, "followup.R"))
  fu_main(c("both","run"))
  p <- readRDS("out/both/plan.rds")
  stopifnot(identical(p$methods, "npmle"), all(read("pip_contrasts")$method == "npmle"),
            nrow(read("mpra_unique_variants")) == 2L, all(read("mpra_unique_variants")$genes == 2L),
            read("mpra_hit_rates")[model == "slider" & bin == 5]$fraction == 1,
            read("mpra_hit_rates")[model == "additive" & bin == 5]$fraction == 0,
            !dir.exists(file.path(p$dir, fu_scopes[1], "sensitivity_unimodal_vs_susie1.0")))
  writeLines("chr1\t102\t103", "input/peaks.bed")
  stopifnot(inherits(try(fu_main(c("both","verify")), silent = TRUE), "try-error"))
  writeLines(c("chr1\t5\t15\t0.5", "chr1\t10\t16\t0.8"), "input/bad.bg")
  stopifnot(inherits(try(fu_track(list(format = "bedgraph", path = "input/bad.bg")), silent = TRUE), "try-error"))
  cat("PASS combined/individual modes, purity rematching, coverage, SNP switches, restart and input checks\n")
}

run_fixture()
