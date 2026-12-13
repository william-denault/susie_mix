# Read the saved correlation matrix only; no fit reads or pair-plot regeneration.
# Source in RStudio, or: Rscript --vanilla SCRIPT [PROJECT_DIR] [ITERATION]
slider_cli_args <- if (sys.nframe() == 0L) commandArgs(TRUE) else character()
slider_project <- if (length(slider_cli_args)) slider_cli_args[1] else Sys.getenv("SUSIE_MIX_PROJECT_DIR",
  if (dir.exists("script/analysis_slider_npmle_unimod_reuse100_20261206")) getwd() else "/project2/mstephens/wdenault/susie_mix")
slider_analysis_dir <- file.path(slider_project, "script/analysis_slider_npmle_unimod_reuse100_20261206")
source(file.path(slider_analysis_dir, "bootstrap.R"), local = TRUE)
source(file.path(slider_analysis_dir, "plot_functions.R"), local = TRUE)
sem_prepare_plot_storage(slider_context)
library(ggplot2)

# Optional subset, using exact saved tissue names. NULL keeps all tissues.
heatmap_tissues <- NULL
heatmap_palette <- "C"  # Sequential plasma: dark purple = lower r, yellow = higher r.
matrix_file <- file.path(slider_context$plot_dir, "joint_delta_correlation_matrix.csv")
if (!file.exists(matrix_file)) stop("Save the tissue correlation matrix first: missing ", matrix_file)
R_heatmap <- as.matrix(read.csv(matrix_file, row.names = 1, check.names = FALSE))
if (!is.numeric(R_heatmap) || nrow(R_heatmap) != ncol(R_heatmap) || nrow(R_heatmap) < 2L ||
    anyDuplicated(rownames(R_heatmap)) || anyDuplicated(colnames(R_heatmap)) ||
    !setequal(rownames(R_heatmap), colnames(R_heatmap)))
  stop("Expected a square numeric correlation matrix with matching unique tissue labels.")
R_heatmap <- R_heatmap[, rownames(R_heatmap), drop = FALSE]
if (!is.null(heatmap_tissues)) {
  if (anyDuplicated(heatmap_tissues) || length(heatmap_tissues) < 2L ||
      !all(heatmap_tissues %in% rownames(R_heatmap))) stop("Choose at least two distinct saved tissue names.")
  R_heatmap <- R_heatmap[heatmap_tissues, heatmap_tissues, drop = FALSE]
}
off_diagonal <- row(R_heatmap)!=col(R_heatmap)
stopifnot(isTRUE(all.equal(unname(R_heatmap),unname(t(R_heatmap)),check.attributes=FALSE)))
# Missing pairwise correlations stay missing; clustering requires all pair distances.
if(all(is.finite(R_heatmap[off_diagonal]))) {
  correlation_distance<-1-R_heatmap;correlation_distance[correlation_distance<0]<-0;diag(correlation_distance)<-0
  tissue_cluster<-hclust(as.dist(correlation_distance),method="average")
  tissue_order<-tissue_cluster$labels[tissue_cluster$order]
} else {
  tissue_cluster<-NULL;tissue_order<-sort(rownames(R_heatmap))
  message("Some correlations are undefined: displaying tissue order without clustering or imputation.")
}
R_clustered<-R_heatmap[tissue_order,tissue_order,drop=FALSE]
# Exclude self-correlations from colour scaling, retaining their original values
# in the CSV. All displayed between-tissue r values remain unchanged.
colour_limits <- range(R_heatmap[off_diagonal],na.rm=TRUE)
if(any(!is.finite(colour_limits)))colour_limits<-c(-1,1)
if (diff(colour_limits) == 0) colour_limits <- c(max(-1, colour_limits[1] - .01), min(1, colour_limits[2] + .01))
heatmap_data <- as.data.frame(as.table(R_clustered), stringsAsFactors = FALSE)
names(heatmap_data) <- c("tissue_y", "tissue_x", "correlation")
heatmap_data$is_diagonal <- heatmap_data$tissue_x == heatmap_data$tissue_y
heatmap_data$tissue_x <- factor(heatmap_data$tissue_x, levels = tissue_order)
heatmap_data$tissue_y <- factor(heatmap_data$tissue_y, levels = rev(tissue_order))
P_heatmap_clustered <- ggplot(heatmap_data, aes(tissue_x, tissue_y)) +
  geom_tile(data = heatmap_data[!heatmap_data$is_diagonal, ], aes(fill = correlation),
            colour = "white", linewidth = .2) +
  geom_tile(data = heatmap_data[heatmap_data$is_diagonal, ], fill = "white", colour = "grey90", linewidth = .2) +
  scale_fill_viridis_c(option = heatmap_palette, limits = colour_limits, name = "Pearson r") +
  coord_fixed() +
  labs(x = NULL, y = NULL, title = "Cross-tissue slider delta correlations",
       subtitle = if(is.null(tissue_cluster))"Alphabetical order; undefined correlations are not imputed"else"Average-linkage hierarchical clustering; distance = 1 - Pearson r",
       caption = sprintf("White diagonal: self-correlations omitted. Colours span between-tissue r = %.3f to %.3f.",
                         colour_limits[1], colour_limits[2])) +
  theme_minimal(base_size = 11) +
  theme(panel.grid = element_blank(),
        axis.text.x = element_text(angle = 60, hjust = 1, size = 8, colour = "grey15"),
        axis.text.y = element_text(size = 8, colour = "grey15"))
if (interactive()) print(P_heatmap_clustered)

heatmap_path <- file.path(slider_context$plot_dir, "joint_delta_correlation_heatmap_clustered.png")
ggsave(heatmap_path, P_heatmap_clustered, width = 14, height = 12, units = "in", dpi = 300, bg = "white")
sem_write(data.frame(tissue = tissue_order, R_clustered, check.names = FALSE),
          file.path(slider_context$plot_dir, "joint_delta_correlation_matrix_clustered.csv"))
sem_write(data.frame(position = seq_along(tissue_order), tissue = tissue_order),
          file.path(slider_context$plot_dir, "joint_delta_tissue_cluster_order.csv"))
sem_save(list(clustering = tissue_cluster, tissue_order = tissue_order, correlation = R_clustered,
  colour_limits = colour_limits, palette = heatmap_palette, distance = "1 - Pearson r", linkage = "average",
  input_csv = normalizePath(matrix_file, winslash = "/"), input_md5 = unname(tools::md5sum(matrix_file))),
  file.path(slider_context$output_dir, "plot_data", "joint_delta_correlation_clustering.rds"))
message("Saved ", length(tissue_order), "-tissue clustered heatmap: ", heatmap_path)
message(sprintf("Between-tissue correlation range: %.3f to %.3f", colour_limits[1], colour_limits[2]))
