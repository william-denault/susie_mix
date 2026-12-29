# Optional integration test against the actual cached Slider BED annotations.
source("script/generate_summary/susie_mix/mix_tracks.R")
spec <- mix18_bed_spec()
lookup <- mix18_bed_reader(spec)
set.seed(1406)
tested <- 0L
for (chr in colnames(spec$files)) {
  tracks <- lapply(spec$files[, chr], readRDS)
  at <- unique(unlist(lapply(tracks, function(z) {
    edge <- c(sample(z$start, 40), sample(z$end, 40))
    c(edge - 1, edge, edge + 1, sample.int(max(z$end), 100))
  })))
  at <- at[at >= 0]
  snps <- paste0("chr", chr, "_", as.integer(at + 1), "_A_C_b38_A")
  expected <- sapply(tracks, function(z) {
    j <- findInterval(at, z$start)
    j > 0 & at < z$end[pmax(j, 1L)]
  })
  stopifnot(all(lookup(snps) == expected))
  # Exercise small windows in the same chromosome using the sparse index.
  for (i in seq_len(10)) {
    ids <- which(abs(at - at[i]) < 5e5)
    stopifnot(all(lookup(snps[ids]) == expected[ids, , drop = FALSE]))
  }
  tested <- tested + length(expected)
}
stopifnot(all(is.na(lookup("chrX_10_A_C_b38_A"))))
message("Verified ", tested, " interval calls against all 66 pooled BED caches.")
