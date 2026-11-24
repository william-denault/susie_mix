root <- commandArgs(TRUE)[1]
report <- file.path(root, "reports/smoke")
d <- read.csv(file.path(report, "summary/gene_summary.csv"))
genes <- read.csv(file.path(root, "inputs/smoke_genes.csv"))
z <- d[d$status == "ok", , drop = FALSE]
stopifnot(nrow(genes) == 3L, setequal(unique(d$gene), genes$gene),
          nrow(z) > 0, all(is.finite(z$sigma2)), all(z$sigma2 > 0),
          all(is.finite(z$V)), all(z$V >= 0),
          all(is.finite(z$nuisance_max_gradient)),
          all(z$nuisance_max_gradient < 1e-5),
          all(z$variance_status %in% c("interior_ML", "null_variance")),
          all((z$variance_status == "null_variance") == (z$V == 0)))
convergence <- do.call(rbind, lapply(genes$gene, function(g) {
  a <- z[z$gene == g, , drop = FALSE]
  stopifnot(nrow(a) > 0)
  data.frame(gene = g, fitted_tissues = nrow(a),
             interior_ML = sum(a$variance_status == "interior_ML"),
             null_variance = sum(a$variance_status == "null_variance"),
             max_gradient = max(a$nuisance_max_gradient))
}))
print(convergence, row.names = FALSE)
cat("Unavailable/skipped gene-tissue rows:", sum(d$status != "ok"), "\n")

results <- file.path(report, "likelihoods")
index <- read.csv(file.path(results, "tissue_index.csv"))
stopifnot(nrow(index) > 0, !anyDuplicated(index$tissue),
          sum(index$n_rows) == nrow(z))
for (i in seq_len(nrow(index))) {
  x <- readRDS(file.path(results, index$rds[i]))
  stopifnot(identical(x$tissue, index$tissue[i]),
            length(x$delta_grid) == 17L,
            max(abs(x$delta_grid - seq(-1, 1, length.out = 17))) < 1e-12,
            is.matrix(x$L), ncol(x$L) == 17L,
            nrow(x$L) == index$n_rows[i],
            nrow(x$L) == nrow(x$row_metadata),
            identical(dim(x$L), dim(x$log_L)),
            identical(dim(x$L), dim(x$log_BF)),
            identical(rownames(x$L), x$row_metadata$row_id),
            all(is.finite(x$L)), all(x$L >= 0),
            all(is.finite(x$log_L)), all(is.finite(x$log_BF)),
            setequal(x$row_metadata$gene, z$gene[z$tissue == x$tissue]))
  if (nrow(x$L)) {
    stopifnot(all(rowSums(x$L) > 0),
              max(abs(x$L - exp(sweep(x$log_L, 1, x$log_scale, "-")))) < 1e-10,
              max(abs(x$log_L - sweep(x$log_BF, 1, x$log_null, "+"))) < 1e-8)
  }
}
print(index[c("tissue", "n_rows", "n_null_variance")], row.names = FALSE)
cat("\nPASS: all three smoke genes have validated fits; exported matrices checked.\n")
cat("Use each nonempty matrix's L field as the row-scaled input to mixsqp.\n")
