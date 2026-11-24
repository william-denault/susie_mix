Fit and visualize ONLY an ash.u-style slider prior from the saved L=1 report.
Open fit_ash_u_density.R in RStudio on RCC, edit the final settings block, and
run the entire file. Requires the analysis packages mixsqp and ggplot2.

The model is a probability measure:
  g = pi_0 * point_mass_at_0 + sum_k pi_k * Uniform[-a_k,a_k].
All coefficients are nonnegative and sum to one. Each CONTINUOUS uniform is
centred at zero, so the density is symmetric and unimodal at zero (a plateau
is allowed). This is ash.u-style, not the asymmetric half-uniform ash.hu model
and not the previous discrete one-sided model. There is no Smooth comparison.
Reference: https://stephenslab.uchicago.edu/assets/papers/Stephens2017-supplement.pdf

Default a_k=0.125,0.250,...,1. An optional separate point mass at zero is
included by include_zero=TRUE. Set FALSE for a purely continuous density.
This point mass means exactly additive slider delta, not absence of an eQTL.
This uses unpenalized mixsqp likelihood fitting; it does not invoke ashr or
add ashr's default regularization of the spike weight.

Only 17 likelihood values per gene were saved. For a continuous component
we approximate likelihood as constant on the nearest-grid-point cells, with
edges -1,-0.9375,...,0.9375,1. B[j,k] is the overlap of cell j with [-a_k,a_k]
divided by 2*a_k. M=L B gives the uniform-component likelihoods for mixsqp.
The point mass uses the exact zero column. No likelihood interpolation or
new SuSiE fitting is performed. Estimated L=1 variances remain frozen.
Widths <=0.0625 are rejected because they fall inside the zero cell and
cannot be distinguished from the point mass using this approximation.
Denser widths are allowed above this limit but do not add likelihood data.

The plotted curve is the FITTED continuous part:
  g_cont(delta)=sum_k pi_k/(2*a_k) * I(abs(delta)<=a_k).
It is a step function, not a smooth kernel curve. Its area is 1-pi_0.
P(delta=0) is shown separately in every tissue's facet label and diagnostics.
No arbitrary spike height is drawn, and the continuous part is not silently
renormalized to one. With include_zero=FALSE the whole curve integrates to 1.

Defaults: p_cutoff=1e-2 (NULL for all eligible genes), floor_divisor=5.
The gene filter uses the existing reader's strict minimum additive p-value
cutoff. Every SNP in a retained gene remains in its saved L=1 likelihood.
The cutoff changes the selected gene population.

The floor affects ONLY the optional exported 17-point initialization table:
  start_j=(1-1/floor_divisor)*fitted_cell_mass_j + 1/(17*floor_divisor).
It does not change the fitted coefficients or the plotted density. All starts
sum to one and satisfy the requested floor. At delta=0 the exported grid mass
includes both the point mass and continuous probability in the central cell;
this grid mass is distinct from pi_0 in diagnostics.csv.

Outputs in a new timestamped folder under run_susie_2026-11-19/density_ash_u/:
- fitted_density.png/pdf: facet_wrap plots of the fitted continuous density;
- components.csv: uniform endpoints and fitted mixture weights, including spike;
- diagnostics.csv: p_zero, continuous_mass, acceptance and KKT diagnostics;
- segments.csv: exact intervals and heights, allowing exact integration;
- curves.csv: the step-plot coordinates;
- weights.csv: raw grid masses and blended starting probabilities;
- starting_prior_ash_u.csv, delta_grid.csv: tissue,w_01,...,w_17 mapping;
- ash_u_density.rds: all results, basis, row IDs, settings and density_plot.
To reload: fit <- readRDS('/path/to/ash_u_density.rds'); print(fit$density_plot).

Empty, uninformative or rejected fits are marked unavailable, with NA fitted
density/weights. Their exported starts are explicitly labelled uniform
fallbacks. Input hashes are checked before and after analysis. The running
minibatch EM, saved likelihoods, earlier scripts and fitted variances remain
unchanged. This script does not submit cluster jobs.

Local validation, 2026-11-19: test_ash_u.R passed using actual mixsqp fits.
Checked exact continuous interval probabilities, symmetry and unimodality,
point-mass separation, recovery of known mixture coefficients, underflow
handling, p filtering, empty/flat and symmetric-uninformative likelihoods,
density area plus spike mass equal to one, with/without-spike models,
positive normalized initialization exports, and unchanged source hashes.
Also tested a previously saved small gene-level likelihood fixture and
rendered the faceted plots. Full RCC/GTEx matrices were not accessed locally.
