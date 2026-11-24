Replacement for the user's pasted smooth/unimodal comparison script.

Open compare_prior_densities_mode0.R in RStudio on RCC, edit the settings in
the final block, then run the file. Requires the already-used mixsqp and
ggplot2 analysis packages and the completed native L=1 report. No new
SuSiE fits or Slurm submissions. No changes to the running minibatch EM.

Smooth is the same 33-centre truncated-normal kernel model as before.
Unimodal is now a mixture of 17 discrete distributions on the saved grid:
- eight uniforms on {-a,-a+0.125,...,0}, a=0.125,...,1;
- a point mass at delta=0 (an additive effect, not a no-effect component);
- eight uniforms on {0,0.125,...,a}, a=0.125,...,1.
The mode is fixed at zero; left and right weights need not be equal. There
is one mixsqp optimization for this model per tissue, with no mode search.

With B[j,k] the probability at delta_j under uniform component k and L[i,j]
the saved gene likelihood, M=L B is the likelihood matrix passed to mixsqp.
Fit mixture coefficients a>=0, sum(a)=1, maximizing sum_i log((M a)[i]).
The fitted 17-point probabilities are p=B a. Thus p increases toward zero
on the left and decreases away from zero on the right. The original fitted
variances remain fixed. The smooth fit retains its grid-cell approximation;
the discrete-uniform fit uses the saved 17 points directly, without interpolation.

Discrete detail: including zero in BOTH families makes this specific basis
stricter than the entire class of zero-mode discrete pmfs. Before blending it
also requires p(0)>=p(-0.125)+p(0.125). This is the literal one-sided discrete
construction in the collaborator's suggestion. A mixture of all intervals
containing zero would represent the full unimodal class. The continuous
half-uniform construction in the ashr supplement does not have this same
shared-atom issue; a density's value at a single endpoint has no mass.
Reference: https://stephenslab.uchicago.edu/assets/papers/Stephens2017-supplement.pdf

Defaults use the latest discussion settings, p_cutoff=1e-2 and
floor_divisor=5. Change p_cutoff to 1e-3 to match the pasted example, or NULL
to use all eligible genes. The p-value is the per-gene minimum additive
p-value used by the existing report reader, with strict p < cutoff.

For initialization only: start=(1-1/floor_divisor)*fitted_mass
+ 1/(17*floor_divisor). Every tissue sums to 1 and every starting point is
at least 1/(17*floor_divisor). The blend preserves the zero-mode constraint.
The raw fit itself is not floored or penalized. Empty, flat or rejected fits
have NA fitted masses and an explicitly labelled uniform fallback start.

Outputs are a NEW timestamped directory under:
run_susie_2026-11-19/density_comparison_mode0/
- prior_estimates_17.png/pdf: both fitted 17-point probability mass functions;
- starting_priors_17.png/pdf: the blended starting priors;
- weights.csv: fitted_mass and starting_weight for both models;
- starting_prior_smooth.csv and starting_prior_unimodal.csv: tissue,w_01..w_17;
- delta_grid.csv, diagnostics.csv, coefficients.csv;
- profiles.csv: a single fixed mode (zero) per tissue, no search;
- densities.csv: the original Smooth continuous curve only;
- density_comparison.rds: results, settings, row identities, fit diagnostics,
  source hashes, basis matrices and plots (prior_plot and start_plot).

The plotted comparison uses PROBABILITY MASS, because a discrete-uniform prior
has no ordinary continuous density. Lines only connect the 17 grid points.
Zero mode is guaranteed but not necessarily unique (plateaus are allowed).
The two families are not nested; the log-likelihoods use the same row scaling
and can be compared on the same selected genes without claiming a nesting.

Local validation, 2026-11-19: test_mode0.R passed with actual mixsqp fits.
Verified unchanged Smooth basis, normalized uniform components, asymmetric
zero-mode mixtures, the additional shared-zero inequality, recovery of a
known categorical-mixture optimum, log-likelihoods separated by 1000 without
loss to underflow, p filtering, empty/flat tissue handling, normalized starts
at blends 10%/20%/50%/100%, unchanged input hashes, exported tables and plots.
Also ran against a previously saved small gene-level likelihood fixture.
The full RCC/GTEx likelihoods were not available locally. No RCC jobs launched.
