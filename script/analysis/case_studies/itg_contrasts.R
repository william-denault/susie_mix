# Exploratory genotype contrasts in GTEx Portal plot data, separate from Portal eQTL tests.
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 2L, !file.exists(args[2]))
d <- read.csv(args[1], na.strings = "", stringsAsFactors = FALSE)
keep <- d$http == 200L
d$significant <- as.logical(d$significant)
n <- as.matrix(d[, c("n_TT", "n_TC", "n_CC")])
mu <- as.matrix(d[, c("mean_TT", "mean_TC", "mean_CC")])
v <- as.matrix(d[, c("sd_TT", "sd_TC", "sd_CC")])^2/n
stopifnot(all(rowSums(n)[keep] == d$n_site[keep]), all(n[keep, ] >= 2),
          all(d$significant == (keep & is.finite(d$pValueThreshold) & d$pValue < d$pValueThreshold)),
          all(abs(d$nes_reported[d$significant]-d$nes[d$significant]) < 1e-4))
contrast <- function(weights, name) {
  u <- sweep(v, 2, weights^2, "*")
  se <- sqrt(rowSums(u))
  df <- se^4/rowSums(u^2/(n-1))
  m <- as.numeric(mu %*% weights)
  hw <- qt(.975, df)*se
  p <- 2*pt(-abs(m/se), df)
  r <- data.frame(mean=m, se, df, lo=m-hw, hi=m+hw, p)
  names(r) <- paste(name, names(r), sep="_")
  r
}
d <- cbind(d, contrast(c(-.5,1,-.5), "gap"), contrast(c(-1,1,0), "step1"),
              contrast(c(0,-1,1), "step2"))
d$gap_median <- with(d, median_TC - (median_TT+median_CC)/2)
d$gap_holm <- NA_real_
d$gap_rank <- NA_integer_
for (release in unique(d$release)) {
  i <- d$release == release & keep
  d$gap_holm[i] <- p.adjust(d$gap_p[i], method="holm")
  d$gap_rank[i] <- rank(-d$gap_mean[i])
}
d$availability <- ifelse(keep, "assessed", ifelse(grepl("sufficient expression",d$note),
                         "expression below threshold", "unavailable"))
write.csv(d, args[2], na="", row.names=FALSE)
print(d[d$tissue=="Liver", c("release","n_site","gap_mean","gap_lo","gap_hi","gap_p","gap_holm","gap_rank")])
print(d[which(d$gap_holm < .05), c("release","tissue","gap_holm")])

