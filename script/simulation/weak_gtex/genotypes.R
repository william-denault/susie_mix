# GTEx v8 genotype source. Adapted from script/simulation_slider_small_delta/
# genotypes.R so the RCC bundle is self-contained. Keep all donor genotypes
# and identifiers inside a worker. Only the locus plan and QC counts are saved.
# The same PLINK extract supplies nested n=150,250,500 samples.

wg_loci <- function(gtf, gene_file, window = 500000L) {
  genes <- unique(trimws(readLines(gene_file, warn = FALSE)))
  genes <- genes[nzchar(genes)]
  # Stream the GTF to avoid any extra compression libraries or GTF cache.
  con <- gzfile(gtf, "rt")
  on.exit(close(con))
  pieces <- list()
  repeat {
    lines <- readLines(con, n = 25000L, warn = FALSE)
    if (!length(lines)) break
    lines <- lines[!startsWith(lines, "#") & grepl("\tgene\t", lines, fixed = TRUE)]
    if (!length(lines)) next
    f <- strsplit(lines, "\t", fixed = TRUE)
    if (any(lengths(f) != 9L)) stop("Invalid gene annotation in ", gtf)
    z <- do.call(rbind, f)
    keep <- z[,3] == "gene" & grepl('gene_type "protein_coding"', z[,9], fixed = TRUE) &
      grepl('gene_name "[^"]+"', z[,9])
    if (!any(keep)) next
    z <- z[keep, , drop = FALSE]
    pieces[[length(pieces) + 1L]] <- data.frame(
      gene = sub('.*gene_name "([^"]+)".*', "\\1", z[,9]),
      chromosome = sub("^chr", "", z[,1]),
      tss = as.integer(ifelse(z[,7] == "+", z[,4], ifelse(z[,7] == "-", z[,5], NA))))
  }
  a <- do.call(rbind, pieces)
  if (!NROW(a)) stop("No protein-coding gene records found in ", gtf)
  # Preserve the original gene-list ordering and first annotation per symbol.
  a <- a[match(genes, a$gene), , drop = FALSE]
  a <- a[a$chromosome %in% as.character(1:22) & is.finite(a$tss) & a$tss > 0, , drop = FALSE]
  if (!nrow(a)) stop("No autosomal gene in the gene list matched the GTEx annotations.")
  a$from_bp <- pmax(0L, a$tss - window)
  a$to_bp <- a$tss + window
  rownames(a) <- NULL
  a
}

wg_genotype_source <- function(project_dir = getwd(),
    datadir = Sys.getenv("SUSIE_MIX_GTEX_DIR", "/project2/mstephens/gtex"),
    plink = Sys.getenv("SUSIE_MIX_PLINK", file.path(datadir, "plink2")),
    gene_file = file.path(project_dir, "data", "genes_protein_coding.txt"),
    plink_memory = as.numeric(Sys.getenv("SUSIE_MIX_PLINK_MEMORY_MB", "8000"))) {
  if (!requireNamespace("data.table", quietly=TRUE)) stop("The GTEx worker needs data.table.")
  if (!is.finite(plink_memory) || plink_memory < 640 || plink_memory != floor(plink_memory))
    stop("Invalid PLINK memory in MiB.")
  bfile <- file.path(datadir, "GTEx_Analysis_2017-06-05_v8_WholeGenomeSeq_866Indiv")
  gtf <- file.path(datadir, "Homo_sapiens.GRCh38.103.chr.reformatted.collapse_only.gene.gtf.gz")
  files <- c(paste0(bfile, c(".bed", ".bim", ".fam")), gtf, gene_file, plink)
  missing <- files[file.access(files, 4L) != 0L]
  if (length(missing)) stop("Missing or unreadable GTEx inputs\n", paste(missing, collapse = "\n"))
  if (.Platform$OS.type != "windows" && file.access(plink, 1L) != 0L)
    stop("PLINK is not executable at ", plink)
  info <- file.info(files)
  signature <- data.frame(path = normalizePath(files, winslash = "/"),
                          bytes = info$size, mtime = as.numeric(info$mtime))
  loci <- wg_loci(gtf, gene_file)
  message("GTEx v8, ", nrow(loci), " autosomal genes. PLINK workspace ", plink_memory, " MiB.")
  list(bfile = file.path(dirname(signature$path[1L]), basename(bfile)),
       plink = normalizePath(plink, winslash = "/"), plink_memory = as.integer(plink_memory),
       loci = loci, files = signature)
}

# Each replicate chooses its own locus with replacement. The same replicate
# always uses the same donors and LD across all methods, PVE, K and delta.
# Do not consume the random numbers used by the phenotype generator.
wg_geno_seed <- function(seed, expr) {
  had <- exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  if (had) old <- get(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  on.exit(if (had) assign(".Random.seed", old, envir = .GlobalEnv) else
    rm(".Random.seed", envir = .GlobalEnv))
  set.seed(seed)
  force(expr)
}

wg_locus_plan <- function(source, n_rep, seed = 1000000L) {
  stopifnot(n_rep >= 1, n_rep == floor(n_rep), seed >= 0, seed == floor(seed),
            as.double(seed) + n_rep <= .Machine$integer.max, nrow(source$loci) > 0L)
  rep_id <- seq_len(n_rep)
  geno_seed <- as.integer(seed) + rep_id
  locus_id <- vapply(geno_seed, function(s)
    wg_geno_seed(s, sample.int(nrow(source$loci), 1L)), integer(1))
  data.frame(rep_id, geno_seed, locus_id, source$loci[locus_id, , drop = FALSE],
             row.names = NULL)
}

# Orient by full-cohort allele frequency, preserving the predictor order.
# The scan's minor-allele and HWE thresholds use the full GTEx cohort.
wg_filter_genotypes <- function(X, geno_seed, gene = "(unknown gene)") {
  sizes <- c(150L,250L,500L)
  stopifnot(is.matrix(X), is.numeric(X), !is.null(colnames(X)),
            !anyDuplicated(colnames(X)), !anyNA(colnames(X)))
  n_cohort <- nrow(X)
  n_raw <- ncol(X)
  if (n_cohort < max(sizes)) stop("Fewer than 500 GTEx donors at ", gene)
  X <- X[, colSums(is.na(X)) == 0, drop=FALSE]
  n_complete <- ncol(X)
  if (!n_complete || any(!X %in% 0:2))
    stop("Expected complete biallelic hard calls at ", gene)
  flip <- colMeans(X) > 1
  if (any(flip)) X[,flip] <- 2 - X[,flip,drop=FALSE]
  maf <- colMeans(X)/2
  good <- maf > .05
  if (!any(good)) stop("No GTEx SNP passes the MAF filter at ", gene)
  X <- X[,good,drop=FALSE]
  maf <- maf[good]
  expected <- n_cohort * rbind((1-maf)^2, 2*maf*(1-maf), maf^2)
  observed <- rbind(colSums(X == 0), colSums(X == 1), colSums(X == 2))
  chi2 <- colSums((observed - expected)^2 / expected)
  X <- X[,pchisq(chi2,df=1,lower.tail=FALSE) >= 1e-8,drop=FALSE]
  n_global_qc <- ncol(X)
  if (!n_global_qc) stop("No GTEx SNP passes the HWE filter at ", gene)
  rows <- wg_geno_seed(geno_seed, {
    # Replay the earlier 500-donor experiment, including its initial file draw.
    sample.int(1L,1L)
    sample.int(n_cohort,max(sizes),replace=FALSE)
  })

  # Within each sample use exactly the additive predictor QC of the GTEx
  # workhorse. Retain sparse genotype classes as LD proxies. Require all
  # three classes to have at least five observations only for causal draws.
  groups <- lapply(sizes,function(n) {
    A <- X[rows[seq_len(n)],,drop=FALSE]
    rownames(A) <- NULL
    copies <- colSums(A)
    vary <- n*colSums(A*A) > copies^2
    A <- A[,copies >= 5 & vary,drop=FALSE]
    storage.mode(A) <- "double"
    supported <- colSums(A==0) >= 5 & colSums(A==1) >= 5 & colSums(A==2) >= 5
    qc <- data.frame(n_cohort,n,n_raw,n_complete,n_global_qc,
                     n_snps=ncol(A),n_eligible=sum(supported))
    list(X=A, eligible=which(supported), qc=qc)
  })
  names(groups) <- as.character(sizes)
  common <- colnames(groups[[1]]$X)[groups[[1]]$eligible]
  if (length(common)<3L)
    stop(gene, " has only ", length(common), " eligible causal SNPs at n=150. ",
         "Each locus needs three SNPs with at least five donors per genotype class. ",
         "Check PLINK and GTEx inputs or create a new plan with a different seed.")
  # A common slot k refers to one physical SNP at all three n, even if
  # subset filtering changes the index or total number of predictors.
  lapply(groups,function(g) {
    idx <- match(common,colnames(g$X))
    stopifnot(!anyNA(idx),all(idx %in% g$eligible))
    g$eligible <- idx
    g$qc$n_common_eligible <- length(idx)
    g
  })
}

wg_plink_call <- function(executable, args, logfile) {
  system2(executable, args = vapply(args, shQuote, ""), stdout = logfile, stderr = logfile)
}

wg_load_genotypes <- function(source, locus, scratch = tempdir(), run_plink = wg_plink_call) {
  stopifnot(nrow(locus) == 1L, locus$locus_id %in% seq_len(nrow(source$loci)))
  region <- source$loci[locus$locus_id, , drop = FALSE]
  if (!all(vapply(names(region), function(k) isTRUE(region[[k]] == locus[[k]]), logical(1))))
    stop("The planned locus differs from the GTEx annotation.")
  fi <- file.info(source$files$path)
  if (!isTRUE(all(fi$size == source$files$bytes & as.numeric(fi$mtime) == source$files$mtime)))
    stop("Genotype inputs changed after the locus plan was created.")
  if (!requireNamespace("data.table", quietly = TRUE)) stop("The GTEx worker needs data.table.")
  private <- tempfile("slider_ld_", tmpdir = scratch)
  if (!dir.create(private, mode = "0700")) stop("Cannot create private PLINK workspace.")
  on.exit(unlink(private, recursive = TRUE), add = TRUE)
  prefix <- file.path(private, "region")
  log <- paste0(prefix, ".console")
  args <- c("--bfile", source$bfile, "--chr", as.character(region$chromosome),
            "--from-bp", format(region$from_bp, scientific = FALSE, trim = TRUE),
            "--to-bp", format(region$to_bp, scientific = FALSE, trim = TRUE),
            "--snps-only", "--max-alleles", "2", "--rm-dup", "exclude-all",
            "--threads", "1", "--memory", as.character(source$plink_memory),
            "--maf", "0", "--recode", "A", "--out", prefix)
  status <- run_plink(source$plink, args, log)
  path <- paste0(prefix, ".raw")
  if (status != 0L || !file.exists(path)) {
    detail <- if (file.exists(log)) tail(readLines(log, warn = FALSE), 10L) else character()
    stop("PLINK failed for ", region$gene, " (exit ", status, ")\n", paste(detail, collapse = "\n"))
  }
  z <- data.table::fread(file = path, data.table = FALSE, showProgress = FALSE,
                         colClasses = list(character = "IID"), nThread = 1L)
  if (ncol(z) <= 6L || names(z)[2] != "IID" || anyNA(z$IID) || anyDuplicated(z$IID))
    stop("Invalid PLINK donor identifiers or no SNPs at ", region$gene)
  X <- as.matrix(z[, -(1:6), drop = FALSE])
  wg_filter_genotypes(X, locus$geno_seed, region$gene)
}
