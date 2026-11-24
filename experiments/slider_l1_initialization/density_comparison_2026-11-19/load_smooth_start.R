# SETTINGS: selects the latest saved comparison for this exact p-value cutoff.
root <- "/project2/mstephens/wdenault/susie_mix/experiments/slider_l1_initialization/run_susie_2026-11-19"
p_cutoff <- 1e-2           # Your screenshot; use 1e-3 for the pasted script's run.
floor_divisor <- 5        # 5: minimum 1/(17*5); 10: minimum 1/(17*10).

library(ggplot2)
stopifnot(length(floor_divisor) == 1, is.finite(floor_divisor), floor_divisor > 1)
if (!is.null(p_cutoff)) stopifnot(length(p_cutoff) == 1,
  is.finite(p_cutoff), p_cutoff > 0, p_cutoff <= 1)
tag <- if (is.null(p_cutoff)) "all_genes" else
  paste0("p_lt_", format(p_cutoff, scientific = TRUE, trim = TRUE))
dirs <- list.dirs(file.path(root, "density_comparison"), recursive = FALSE)
dirs <- dirs[startsWith(basename(dirs), paste0(tag, "_"))]
files <- file.path(dirs, "density_comparison.rds")
files <- files[file.exists(files)]
if (!length(files)) stop("No saved comparison found for ", tag,
  ". Check p_cutoff and the folders under root/density_comparison.")
saved_file <- files[order(file.info(files)$mtime, decreasing = TRUE)][1]
comparison <- readRDS(saved_file)
stopifnot(isTRUE(all.equal(comparison$settings$p_cutoff, p_cutoff)))
cat("Loaded:", saved_file, "\n")

# Use fitted_mass: these are the original masses BEFORE the old 5% blend.
d <- comparison$weights[comparison$weights$model == "Smooth", ]
tissues <- comparison$settings$tissues
diag <- comparison$diagnostics[comparison$diagnostics$model == "Smooth", ]
stopifnot(length(tissues) > 0, !anyDuplicated(tissues), !anyDuplicated(diag$tissue))
idx <- match(tissues, diag$tissue)
bad <- tissues[is.na(idx) | is.na(diag$accepted[idx]) | !diag$accepted[idx]]
if (length(bad)) stop("Smooth fits unavailable for: ", paste(bad, collapse = ", "))

grid <- seq(-1, 1, length.out = 17)
fitted <- t(vapply(tissues, function(tissue) {
  z <- d[d$tissue == tissue, ]; z <- z[order(z$delta), ]
  stopifnot(nrow(z) == 17, max(abs(z$delta-grid)) < 1e-12,
    all(is.finite(z$fitted_mass)), all(z$fitted_mass >= 0),
    abs(sum(z$fitted_mass)-1) < 1e-8)
  z$fitted_mass/sum(z$fitted_mass)
}, numeric(17)))
dimnames(fitted) <- list(tissues, sprintf("w_%02d", 1:17))

minimum_weight <- 1/(17*floor_divisor)
uniform_blend <- 1/floor_divisor
prior <- (1-uniform_blend)*fitted + minimum_weight
stopifnot(all(is.finite(prior)), all(prior >= minimum_weight-1e-12),
          max(abs(rowSums(prior)-1)) < 1e-12)
checks <- data.frame(tissue = tissues, sum = rowSums(prior),
  min_percent = 100*apply(prior, 1, min),
  additive_percent = 100*prior[, which(grid == 0)], row.names = NULL)
print(checks, row.names = FALSE)

# New files beside the saved comparison; the original results stay intact.
prefix <- file.path(dirname(saved_file), paste0("smooth_start_floor_1_over_",
  format(17*floor_divisor, scientific = FALSE, trim = TRUE)))
write.csv(data.frame(tissue = tissues, prior, row.names = NULL),
          paste0(prefix, ".csv"), row.names = FALSE)
saveRDS(list(prior = prior, delta_grid = grid, fitted_mass = fitted,
  minimum_weight = minimum_weight, uniform_blend = uniform_blend,
  p_cutoff = p_cutoff, source_rds = saved_file, checks = checks),
  paste0(prefix, ".rds"))

# Compare the unblended estimate with the new starting prior.
plot_df <- data.frame(tissue = rep(tissues, each = 17),
  delta = rep(grid, length(tissues)),
  fitted_mass = as.vector(t(fitted)), starting_weight = as.vector(t(prior)))
plot_df <- rbind(
  transform(plot_df, weight = fitted_mass, version = "Smooth estimate"),
  transform(plot_df, weight = starting_weight, version = "Starting prior"))
p <- ggplot(plot_df, aes(delta, weight, colour = version)) +
  geom_vline(xintercept = grid, linetype = "dashed", colour = "grey85", linewidth = .25) +
  geom_hline(yintercept = minimum_weight, linetype = "dashed", colour = "grey40") +
  geom_line(linewidth = .6) + geom_point(size = .8) +
  facet_wrap(~tissue, ncol = 4) +
  scale_colour_manual(values = c("Smooth estimate" = "#0072B2", "Starting prior" = "#D55E00")) +
  scale_y_continuous(labels = function(z) paste0(round(100*z), "%")) +
  labs(title = "Smooth estimates and positive 17-point starting priors",
    subtitle = sprintf("%s; %.0f%% uniform blend; minimum %.3f%% per point",
      tag, 100*uniform_blend, 100*minimum_weight),
    x = "Delta", y = "Prior probability", colour = NULL) +
  theme_bw() + theme(legend.position = "bottom", panel.grid.minor = element_blank(),
                    panel.grid.major.x = element_blank())
print(p)
for (ext in c("png", "pdf")) ggsave(paste0(prefix, ".", ext), p,
  width = 14, height = max(5, 2.1*ceiling(length(tissues)/4)+1.5), dpi = 180)
cat("Saved starting priors and plots with prefix:\n", prefix, "\n")
