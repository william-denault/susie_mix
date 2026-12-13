# One-tissue prior-recovery simulation

Open `run_simulation.R` in RStudio, edit `CONFIG`, and Source for the original backend. Requires the
original `susieRSlidePrior >= 0.3.0`, `mixsqp`, and `ggplot2`. No refitting or
modification of real GTEx results occurs. `run_local.R` is the Windows-library
launcher used for the included experiment; RCC users need only the main script.

For the faster backend, keep `run_fast.R`, `run_simulation.R`, and
`fast_slider.cpp` together and Source `run_fast.R`. This additionally needs
Rcpp, RcppArmadillo and a C++ compiler. It runs the same sufficient-statistic
IBSS/EM equations in C++, including the posterior refresh after each effect-variance
update and the same ELBO convergence test. It does not use a different statistical
approximation. Validation against 144 original-package fits (24 genes, two L
values, three priors) matched iteration counts exactly and posterior moments,
counts, variances and ELBO within 1e-6. Errors and timings are in
`fast_validation.csv`; the check is reproducible with `validate_fast.R`.

The full scientific run is in **`results_18000_fast`**. It reuses all
18,000 original-package L=1 fits, then uses the validated fast backend for
the multi-effect and variance-refresh stages. `results_18000` preserves the
earlier native run's checkpoints and is not the completed 60-update result.

## Design

- One tissue, 18,000 genes, 500 individuals and 100 candidate SNPs per gene.
- The number of distinct causal SNPs is uniform on 1, 2, 3, 4. All 100 candidates
  are fitted; the causal identities and true number are never supplied to fits.
- Total target PVE per gene is uniform on 0.15--0.25, not that amount per SNP.
  The genetic signal is scaled to sample variance equal to the target; independent
  Gaussian noise has theoretical variance 1 minus the target. Thus the target is
  exact conditional on the generated signal and theoretical noise variance;
  realized finite-sample noise/phenotype variance can fluctuate.
- Independent HWE genotypes, generating MAF uniform on 0.20--0.45, conditioned
  on at least five observations of each genotype class. This deliberately simple
  first benchmark has no LD, rare variants, genotype-forced additive SNPs, or
  null genes. It is not a realistic GTEx performance estimate.
- Coding is `G + delta * I(G == 1)`, on the original grid -1, -0.875, ..., 1.
  Causal predictors are standardized for simulation, assigned random coefficient
  signs and equal individual contribution variances, then jointly rescaled.
  Fitting uses the original hard calls and `standardize = FALSE`.
- Each causal slider is sampled independently. P(delta=0)=0.5; the negative
  side has mass 0.2 with heights 1,2,...,8; the positive side has mass 0.3 with
  heights 8,7,...,1. Both sides are normalized by 36. Every grid point has positive
  mass, including endpoints: 0.2/36 at -1 and 0.3/36 at +1.
- Per-gene RNG seed is `seed + gene_index`. A separate seed fixes one shared,
  shuffled partition into 60 batches of 300 genes. Every gene appears once in
  the minibatch pass. Both starting priors use identical genes and batches.

## Fits and alternatives

1. Native L=1 fit per gene under a uniform slider prior, estimating both residual
   variance and effect variance. Freeze those estimates and average likelihoods
   over all candidate SNPs, using a uniform SNP prior.
2. Fit the tissue prior to the resulting 18,000-by-17 likelihood matrix using
   either unrestricted NPMLE or an asymmetric discrete prior unimodal at zero.
   The latter uses the exact convex hull of 81 uniforms on all contiguous grid
   intervals containing zero. KKT checks use every component. There are **no
   pseudocounts or smoothing penalties** in these mixture fits.
3. Initialize each online path with `0.001 + (1 - 17*0.001)*pi_hat`, which sums
   to one and guarantees a 0.001 floor. This is a 1.7% uniform blend. The floor
   is used only at initialization, not imposed after every update.
4. For each minibatch, fit multi-effect models with L=4 (the design's
   upper bound), estimating variances, starting fresh at the current tissue
   prior. Use `tol=0.001`, initially at most 200 inner iterations; an unconverged
   fit is warm-retried with 2,000 iterations. An unresolved failure stops the run
   rather than silently excluding the gene. The L=1 fits use `tol=1e-5`.
   The compiled backend performs the equivalent loop up to 2,000 iterations
   without restarting at 200; iterations beyond 200 are flagged in diagnostics.
5. Pool free-slider posterior counts over all effects with V>0, without credible-set
   selection. Update the sufficient-statistic vector
   `S_new = 0.2*S_old + 0.8*batch_counts/300`, then normalize it to get the prior.
   `S_initial = 4*pi_initial` uses the fitted upper bound, not the true causal count.
   Both online paths update unrestricted weights: unimodality is an initialization
   constraint, not a constraint on subsequent minibatch updates.

The comparison includes these inexpensive alternatives:

- **Pooled:** normalize counts summed over all 60 batches. No extra gene fits.
  These posteriors were obtained under the evolving priors, so this is a
  fixed-posterior M-step, not a converged global empirical-Bayes fit.
- **Average:** arithmetic average of the last 20 online prior vectors. No extra
  gene fits. During monitoring the average uses up to the last 20 available updates.
- **Refreshed L1:** one additional L=1 fit per gene under the fixed, floored starting
  prior, re-estimating variances. Refit the mixture weights once on those new
  frozen-variance likelihoods, with the same unrestricted/unimodal constraint
  as the corresponding starting method. This can be run without multi-effect fits.
- **Frozen multi NPMLE / Unimodal0:** after each multi-effect gene fit, reconstruct
  its final partial residual for each V>0 effect from the joint coefficient moments,
  freeze residuals and variances, and save the 17 SNP-marginalized likelihoods.
  Refit unrestricted/unimodal weights to the combined matrix after the pass.
  There are no extra iterative gene fits, but computing and storing the residual
  likelihoods and running SQP do cost time. This maximizes a frozen conditional-effect
  surrogate, not full multi-effect gene evidence. It can produce sparse priors again.

For gene i, effect l, tissue t (only one here), and slider j, that last score is
`S_t(pi_t) = sum_{i,l} log(sum_j pi_tj M_iltj)`. Different online paths generate
different frozen matrices, so their raw surrogate objective values are not a
common full-model comparison. Recovery is evaluated against the known generating
prior and the realized causal-effect frequencies instead.

## Reading results

`results_18000_fast/result.rds` is the final compact result, including priors, trajectories, truth,
realized frequencies, generating parameters, diagnostics and metrics.

- `metrics.csv`: total variation distance to the generating and realized priors,
  RMSE, mass at zero, discrete P(|delta|>0.3), number of weights below 1e-6, and
  KL(true || estimate). KL is legitimately infinite if an estimate assigns zero
  to a point with positive true probability; this is not silently floored.
- `initialization.png/pdf`: the two raw L=1 estimates, generating prior (black),
  and empirical frequencies among the simulated causal effects (grey).
- `online_NPMLE.png/pdf`, `online_Unimodal0.png/pdf`: floored starting prior,
  final minibatch prior, pooled counts and trailing average, with truth references.
- `cheap_NPMLE.png/pdf`, `cheap_Unimodal0.png/pdf`: variance-refreshed L=1 and
  the two frozen multi-effect likelihood fits, with truth references.
- `recovery_trajectory.png/pdf`, `history.csv`: recovery as genes are processed.
- `causal_effects.csv`, `gene_design.csv`: full simulated truth and variance audit.
- `l1_diagnostics.csv`, `multi_diagnostics.csv`: fit status, variance, inner iterations,
  retry/warning counts and measured elapsed time inside each gene fit. Summed
  per-fit elapsed times are not wall-clock times for the parallel experiment.
- `l1_likelihoods.rds`, `alternative_likelihoods.rds`: reusable frozen matrices.
  These omit row constants independent of slider/mixture weights.

Dots mark values below 1e-6; triangles mark the rest. Plotting does not change
stored probabilities. These are discrete masses, not continuous density heights.
Truth is used only in simulation and evaluation, never to choose fitted priors,
effect counts, stopping times, or a preferred iterate.

This is one simulated dataset and one batch ordering. Its recovery errors are
descriptive, not confidence intervals or a repeated-simulation calibration study.
The generating truth satisfies the zero-mode restriction, so that model has a
correct structural assumption in this benchmark. Other truths may favor NPMLE.

## Compute and restarting

The two L=1 initial priors share 18,000 native L=1 fits. Each online path costs
18,000 L=4 fits. Each variance-refresh alternative adds 18,000 L=1 fits.
Pooled/averaged estimates add no gene fitting; frozen-matrix alternatives reuse
the multi-effect fits. There are no costly full-data scoring refits after the pass.

The default starts 12 local R workers; reduce `workers` to suit the machine.
R workers need localhost socket connections. On restricted machines use
`workers=1` or run in an environment allowing local worker connections.
This script runs locally in RStudio/Rscript and does not submit cluster jobs.

Outputs default to `results_prior_recovery_18000_2026-12-01` under the working
directory. The original local launcher used `results_18000` beside these scripts;
the fast launcher uses `results_18000_fast` there.
Each batch is checkpointed. Rerunning with the same scientific configuration and
package versions resumes saved work; changed scientific settings require a new
output directory. Do not edit scientific helper code and reuse old checkpoints.
Plots and `running_result.rds` update every 10 minibatches. Original genotype
matrices are not stored: they can be regenerated exactly from gene seeds in the
recorded R environment. No real-data fit or result is overwritten.

## Validation

`validate_simulation.R` runs a separate 120-gene native-fitter experiment. It
checks positive/normalized truth, target signal variance, direct likelihood
agreement with a native fixed-variance fit, reconstruction of fitted contributions,
known unrestricted/unimodal mixture optima, batch count updates, pooled counts,
and exact reuse of checkpointed estimates. The small pilot is a software check,
not the requested scientific result. See `results_18000_fast` for the full experiment.

## Observed results for this dataset

The completed run contains 44,939 causal effects (mean 2.497 per gene). All
18,000 initial L=1 fits and 36,000 multi-effect fits converged within 200 iterations.
The fast backend was additionally checked against 3,000 actual native multi-effect
fits from this dataset: maximum count discrepancy 5.4e-14 and maximum frozen
log-likelihood discrepancy 5.0e-13 (`batch_backend_validation.csv`).

Total variation distance is half the sum of absolute probability errors; smaller
is better. Columns identify the initialization, except in the first row where
they identify the original L=1 estimator.

| Estimator | NPMLE start | Zero-mode start |
| --- | ---: | ---: |
| Raw L=1 | 0.1278 | 0.0484 |
| Floored starting prior | 0.1204 | 0.0492 |
| After 60 minibatch updates | 0.1210 | 0.0476 |
| Pooled posterior counts | 0.1199 | 0.0451 |
| Mean of last 20 online priors | 0.1209 | 0.0494 |
| Extra L=1 variance-refresh pass | 0.1449 | 0.0503 |
| Frozen multi-effect likelihoods, NPMLE refit | 0.1268 | 0.1193 |
| Frozen multi-effect likelihoods, zero-mode refit | 0.0379 | 0.0379 |

One pass did not substantially remove initialization dependence. The original
NPMLE assigned exact zero to two true-positive grid points; the positive start
and online updates retained positive weights, but a deep trough persisted near
delta=0.5. The zero-mode constraint helps here because the truth satisfies it.
The best recovery among these comparisons came from the zero-mode frozen-effect
refit, with nearly identical results from either starting path. It is an attractive
calculation to examine when likelihoods are already available, but its objective
is the conditional surrogate described above. It is not a converged full-model MLE.

The fitted variance estimates remained positive for all four fitted components
per gene, while there were on average 2.497 true effects. This does not imply
four significant effects per gene. Weak components are included in prior updates;
they can retain substantial dependence on the input prior. This is a reason to
be cautious about interpreting a single pass as removing initialization effects.

`recovery_overview.png/pdf` shows the L=1 and final online priors, with an enlarged
view of nonzero grid probabilities. `recovery_and_work.csv` records errors and
gene-fit counts for each alternative. `final_audit.csv` and
`validation_summary.txt` record the completed-run checks. No replicated-simulation
uncertainty is claimed from this single run.

The downloadable bundle keeps compact completed results under `example_results`
so rerunning `run_fast.R` starts a separate `results_18000_fast` directory.
It omits the large per-batch checkpoints and compiled binary cache. Extract it,
open `experiments/slider_prior_recovery_sim_2026-12-01/run_fast.R` in RStudio,
and Source. Edit the shared CONFIG in `run_simulation.R` first if needed.
To reproduce the validation scripts, set the working directory to the extracted
bundle root. Native-versus-fast batch checkpoint validation requires the original
local checkpoints; its numerical comparison is included in the bundle.
