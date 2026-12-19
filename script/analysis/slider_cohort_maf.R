# On RCC, use the union of the two priors' lead_snp columns for one PLINK run.
# Returns one folded frequency per unique input label in first-occurrence order.
# This is the 866-donor orientation cohort, before tissue donor selection.
slider_cohort_maf <- function(snps, datadir = "/project2/mstephens/gtex") {
  snps <- unique(as.character(snps))
  if (!length(snps) || anyNA(snps) || any(!nzchar(snps) | grepl("[[:space:]]", snps)))
    stop("Supply nonempty SNP IDs without whitespace.")
  # PLINK --recode A appends the counted allele to the original .bim ID.
  # Keep both alleles and the build in the ID. Allow bare .bim IDs as well.
  ids <- sub("_[ACGT]$", "", snps)
  requested <- unique(ids)
  bfile <- file.path(datadir, "GTEx_Analysis_2017-06-05_v8_WholeGenomeSeq_866Indiv")
  plink <- file.path(datadir, "plink2")
  paths <- c(plink, paste0(bfile, c(".bed", ".bim", ".fam")))
  if (any(!file.exists(paths))) stop("Missing ", paths[!file.exists(paths)][1L])
  fam <- read.table(paste0(bfile, ".fam"), colClasses = "character",
                    quote = "", comment.char = "", na.strings = character())
  if (nrow(fam) != 866L || ncol(fam) < 2L || anyDuplicated(fam[[2L]]))
    stop("Expected 866 unique GTEx donor IDs in the .fam file.")

  # Keep PLINK logs and the individual genotypes in a private temporary
  # directory. Close the input stream before deleting it, even on errors.
  scratch <- tempfile("slider_cohort_")
  if (!dir.create(scratch, mode = "0700")) stop("Cannot create private PLINK directory.")
  on.exit(unlink(scratch, recursive = TRUE, force = TRUE), add = TRUE)
  extract <- file.path(scratch, "ids.txt")
  prefix <- file.path(scratch, "cohort")
  writeLines(requested, extract)
  args <- c("--bfile", shQuote(bfile), "--extract", shQuote(extract),
            "--snps-only", "--max-alleles", "2", "--rm-dup", "exclude-all",
            "--threads", "1", "--recode", "A", "--out", shQuote(prefix))
  status <- system2(plink, args, stdout = paste0(prefix, ".out"), stderr = paste0(prefix, ".err"))
  raw <- paste0(prefix, ".raw")
  if (status != 0L || !file.exists(raw)) stop("PLINK extraction failed (status ", status, ").")

  # Stream one donor at a time. The .raw header may have a different order
  # from the extract list. Never infer an allele from the SNP's position.
  con <- file(raw, "rt")
  on.exit(close(con), add = TRUE, after = FALSE)
  header <- strsplit(readLines(con, n = 1L), "[[:space:]]+")[[1L]]
  variants <- header[-(1:6)]
  returned <- sub("_[ACGT]$", "", variants)
  if (header[2L] != "IID" || any(variants == returned) || anyDuplicated(returned) ||
      !setequal(returned, requested))
    stop("PLINK header or SNP IDs disagree with the request. Missing ",
         length(setdiff(requested, returned)), " of ", length(requested), " SNPs.")
  copies <- numeric(length(returned))
  donors <- character(nrow(fam))
  for (i in seq_along(donors)) {
    line <- readLines(con, n = 1L)
    if (!length(line)) stop("PLINK exported fewer than 866 donors.")
    values <- strsplit(line, "[[:space:]]+")[[1L]]
    if (length(values) != length(header)) stop("Unexpected genotype row length.")
    donors[i] <- values[2L]
    calls <- values[-(1:6)]
    if (any(!calls %in% c("0", "1", "2"))) stop("Missing or invalid hard-call genotypes.")
    copies <- copies + as.numeric(calls)
  }
  if (length(readLines(con, n = 1L)) || anyDuplicated(donors) || !setequal(donors, fam[[2L]]))
    stop("Exported donor IDs differ from the 866 GTEx donors.")
  total <- 2 * length(donors)
  maf <- pmin(copies, total - copies) / total
  setNames(maf[match(ids, returned)], snps)
}
