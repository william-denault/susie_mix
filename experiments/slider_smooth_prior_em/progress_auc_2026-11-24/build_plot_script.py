"""Apply the requested normalized piecewise-linear AUC to the supplied R plot script."""
from pathlib import Path

repo=Path(__file__).resolve().parents[3]
source=Path('C:/Users/willi/.codex/attachments/460a3cb4-f2c0-49a9-ab8e-c293b2420d0e/Pasted text.txt')
s=source.read_text(encoding='utf-8-sig')

helper=r'''
# Normalized area under the piecewise-linear curve connecting the grid weights.
# The fitted prior remains discrete; this is a continuous plotting approximation.
# Integrate only over [min(grid), max(grid)], with zero density outside.
tail_probability_auc <- function(grid, weights, threshold) {
  stopifnot(
    is.numeric(grid), is.numeric(weights),
    length(grid) >= 2L, length(weights) == length(grid),
    all(is.finite(grid)), all(diff(grid) > 0),
    all(is.finite(weights)), all(weights >= 0),
    is.numeric(threshold), length(threshold) == 1L,
    is.finite(threshold), threshold >= 0
  )

  # Adding interval boundaries makes the trapezoidal calculation exact
  # for the chosen linear interpolation, even between slider grid points.
  area <- function(lower, upper) {
    lower <- max(lower, grid[1L])
    upper <- min(upper, grid[length(grid)])
    if (lower >= upper) return(0)
    x <- sort(unique(c(lower, grid[grid > lower & grid < upper], upper)))
    y <- approx(grid, weights, xout = x, method = "linear")$y
    sum(diff(x) * (head(y, -1L) + tail(y, -1L)) / 2)
  }

  total_area <- area(grid[1L], grid[length(grid)])
  if (!is.finite(total_area) || total_area <= 0) {
    stop("The interpolated prior must have positive total area.")
  }
  tail_area <- area(grid[1L], -threshold) +
    area(threshold, grid[length(grid)])
  # Clamp only floating-point roundoff. > and >= agree for this continuous curve.
  min(1, max(0, tail_area / total_area))
}
'''
s=s.replace('tail_threshold <- 0.5',
'''tail_threshold <- 0.5  # Any nonnegative threshold, e.g. 0.35 or 0.6.
plot_iterations <- 1L   # Your current pass-001 view; use 0:3 for all passes.''',1)
s=s.replace('weight_columns <- sprintf("w_%02d", 1:17)',
            'weight_columns <- sprintf("w_%02d", 1:17)\n'+helper,1)
start=s.index('root0="/project2/')
end=s.index('if (file.exists(history_file))',start)
s=s[:start]+'''# Read the cumulative root history once, then select the desired passes.
history_file <- file.path(root, "prior_history.csv")

'''+s[end:]
s=s.replace(' %>%p\n',' %>%\n')
s=s.replace('prior_history0 <- read_csv(history_file0, show_col_types = FALSE)\n','')
s=s.replace('prior_history = rbind(prior_history0, prior_history)\n','')
s=s.replace('  filter(.data$iteration <= .env$last_iteration) %>%',
'''  filter(.data$iteration <= .env$last_iteration,
         .data$iteration %in% .env$plot_iterations) %>%''',1)
s=s.replace('No starting prior or committed update found in the selected history.',
            'No priors for the selected plot_iterations yet. Use plot_iterations <- 0:3 to include all available passes.')
s=s.replace('# Latest prior mass in the two tails, separately for each tissue --------',
            '# Latest normalized tail area, separately for each tissue --------------')
s=s.replace('tail_mass = sum(w[latest, abs(slider) >= tail_threshold]),',
            'tail_mass = tail_probability_auc(slider, w[latest, ], tail_threshold),',1)
s=s.replace('Latest displayed prior mass for |delta| >= ',
            'Latest normalized AUC approximation for |delta| > ')
s=s.replace('''  latest_mass <- sum(
    w[nrow(w), abs(slider) >= tail_threshold]
  )''','''  latest_mass <- tail_probability_auc(
    slider, w[nrow(w), ], tail_threshold
  )''',1)
s=s.replace('"%s\\nP(|delta| >= %g) = %.2f%%"',
            '"%s\\nAUC: P(|delta| > %g) = %.2f%%"',1)
s=s.replace('ylab = "Slider prior probability"',
            'ylab = "Grid prior weight (linear interpolation)"',1)
s=s.replace('  abline(v = 0, col = "grey80")',
'''  abline(v = 0, col = "grey80")
  if (tail_threshold > 0 && tail_threshold < max(abs(slider))) {
    abline(v = c(-tail_threshold, tail_threshold), col = "grey65", lty = 3)
  }''',1)
s=s.replace('# All prior curves are shown; the title describes the LATEST curve.',
'''# All selected prior curves are shown; the title describes the LATEST curve.
# Heights remain grid weights. The title is tail area divided by total area.''',1)
s='# Tail areas use normalized linear interpolation; the underlying EM priors are unchanged.\n'+s
dest=repo/'output/plot_slider_progress_auc_2026-11-24.R'
dest.write_bytes(s.encode('utf-8'))
print(dest)
