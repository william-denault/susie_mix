Slider-prior experiments: EM, SQUAREM, DAAREM and online EM
========================================================

Open 02_slider_prior/compare_slider_em_squarem.R in RStudio and click Source.
It remains one self-contained R script; edit SETTINGS at the top.
Requires your original susieRSlidePrior >= 0.3.0 package. If missing, the CRAN
daarem package is installed on first use (internet access required). Set
install_missing_packages=FALSE to install it yourself with install.packages("daarem").
No SQUAREM or plotting package is required.

Current design and starts
  Preserved settings: 1000 genes, 100 SNPs per gene, 500 individuals, 40% target
  total PVE, four causal SNPs and four workers. Original 17-point slider grid:
  seq(-1, 1, length.out=17), with coding x + delta * I(x == 1).
  Four distinct causal SNPs per gene draw slider values independently from
  the true prior. Its zero probability is 0.50; the other 0.50 is distributed
  over nonzero points proportionally to 1-abs(delta), reaching zero at +/-1.
  Both true probabilities and realized causal frequencies are saved/plotted.

  uniform: 1/17 at every point.
  step: preserves your current step_probability_at_zero=0.90. The other 0.10
    preserves the relative step heights away from zero. For half_width=0.25,
    each of four nonzero central points gets 1/90, and each of twelve outer
    points gets 1/216. Central heights remain 2.4 times the outer heights.
    Edit step_probability_at_zero to change the spike; true zero mass stays 0.50.
  near_truth: near_truth_fraction * true_prior + (1-near_truth_fraction)/17.
    With fraction=0.90, zero mass is 0.4558824. This uses the population truth
    and is a simulation diagnostic unavailable when the true prior is unknown.
  top_eqtl: data-based initialization from one selected SNP per gene (below).

  Defaults run four methods from four starts: 16 fits on identical data and
  frozen shared gene initialization. Online runs use identical sampled batches.
  For eight fits instead, set these SETTINGS entries before clicking Source:
    starts = c("uniform", "top_eqtl"),
    methods = c("EM", "SQUAREM", "DAAREM", "Online EM"),
  You may also select fewer methods.

Top-eQTL initialization
  Rank every SNP in each gene by squared marginal additive correlation with y,
  including an intercept, and select the strongest. No causal labels or true
  prior weights enter selection or estimation. No significance cutoff is used.
  Fit this one SNP with L=1 and a uniform slider prior to calibrate coefficient
  prior variance and residual variance once. Freeze those nuisance estimates
  and cache 17 Gaussian-integrated likelihoods per gene. Estimate common slider
  weights by cheap mixture EM on this matrix, retaining slider uncertainty.
  Forced-additive or zero-variance effects are excluded from the evidence pool.
  Finally blend with 5% uniform mass (top_eqtl_uniform_mix) so later full fits
  can use every grid point. Save both the raw and blended weights.

  This requires one single-SNP fit per gene; subsequent initializer iterations
  do not refit genes. It is an initialization heuristic: additive SNP selection
  can favor particular effect sizes and slider values, and a one-SNP model
  ignores other causal effects. It need not estimate the population prior
  without bias. All final methods still fit all SNPs with fit_L=4 and reestimate
  nuisance parameters in the usual full model.

Methods and fair accounting
  EM normalizes pooled delta_prior_counts. SQUAREM accelerates that map with
  feasibility and ELBO safeguards. Forced-additive SNPs, null columns and V=0
  effects supply no slider counts. No credible-set filter or pseudocount enters
  these updates. Gene fits estimate coefficient variances and residual variance.

  DAAREM uses the actual CRAN daarem implementation with its damping and
  objective checks. Parameters are 16 log-ratios relative to the zero-point
  probability, keeping every proposal positive and normalized. The objective
  supplied to DAAREM is the summed ELBO, which the package MAXIMIZES. A machine
  floor only prevents log(0)/underflow; it is not statistical smoothing.
  Identical objective/map evaluations are cached. All new full evaluations,
  including rejected trials and objective checks, count toward the budget.
  Accepted iterates and trial evaluations are recorded separately. Budget exit
  returns the last accepted, scored iterate. Convergence uses the same
  probability-scale EM-map residual as the other methods.

  These are nested variational gene fits: summed ELBO is not exact marginal
  likelihood. Exact-EM guarantees do not automatically apply. DAAREM is not
  assumed to outperform SQUAREM universally. Compare ELBO, residual and time;
  optimization progress and recovery of the generating prior are distinct.

  Online batches contain genes (default online_batch_size=10). Unnormalized
  posterior counts per gene are averaged before normalization:
    s_new = (1-rho) * s_old + rho * batch_counts / batch_size
    prior = s_new / sum(s_new)
  The learning rate decreases with update index. Averaging normalized batch
  priors would misweight batches with different active posterior mass.
  Online ELBO need not increase monotonically. Full-data monitoring does not
  update online sufficient statistics or select the best iterate.

  max_evaluations=40 permits EACH fit at most 40*n_genes full-model gene fits.
  SQUAREM/DAAREM trials and online diagnostics/final scoring are included.
  status=evaluation_budget is not convergence. Increase the budget if needed.
  Shared uniform initialization and worker setup are reported separately.
  Top-eQTL initialization is additional setup, outside this full-model budget.
  Its seconds and number of single-SNP fits are reported separately.
  summary.csv: start_specific_seconds assigns setup to top-eQTL runs;
  seconds_including_start adds it to fitting time. Add shared_preparation_seconds
  for common setup too. The initializer is actually computed once and shared
  across methods. Plot time axes show optimization time, excluding setup.

Running, plots and files
  Source starts and closes workers automatically; use workers=1 for sequential
  execution. Each run uses a new timestamped results_triangular_online subfolder
  beside the script (or under getwd() if pasted directly). The full path is
  printed. Existing results are retained.
  comparison.png shows starts, estimates by start, and objective versus work.
  convergence.png shows objective versus work/time, EM residual and L1 error.
  Both PNGs are saved; on-screen plotting is also attempted. Redraw with:
    plot_slider_comparison(slider_comparison)
    plot_slider_comparison(slider_comparison, view="convergence")

  prior_definitions.csv: true, realized and selected starting priors.
  priors.csv: all selected final priors.
  summary.csv, history.csv, weight_history.csv: method/start results and paths.
  online_batches.csv: paired batches and learning rates.
  daarem_evaluations.csv: costly DAAREM evaluations, including trials.
  top_eqtl_selected_snps.csv: selected SNPs, associations and nuisance fits.
  top_eqtl_summary.csv, top_eqtl_history.csv: initializer work and convergence.
  top_eqtl_prior.csv: raw estimated prior and blended starting weights.
  top_eqtl_initialization.rds: complete initializer and cached evidence.
  causal_snps.csv, gene_summary.csv: simulation and sampled PVE.
  simulated_genes.rds, comparison.rds: data, configuration and results.
  *_fit.rds: each completed method/start checkpoint.
  sessionInfo.txt: R and package versions.
  Method/start-specific files are created only when selected.

Simulation details
  Independent HWE SNPs have MAFs from 0.20 to 0.45, conditioned on at least
  five observations in every genotype class. Causal predictors have equal
  individual signal variances. The combined signal is rescaled to variance
  pve; independent noise has theoretical variance 1-pve. Sample PVE varies.
  fit_L=4 uses the known number of effects; 10 matches the production upper
  bound. Causal identities never enter the fitting model. The true prior
  constructs the near-truth start and assesses recovery, but does not enter
  subsequent estimation updates or stopping decisions.

Validation and earlier examples
  Optional: source("02_slider_prior/tests/test_slider_experiment.R") from the
  repository root, with daarem installed. Tests cover all 16 small comparisons,
  known fixed points, independent mixture optimization, budgets, cached
  likelihoods versus the original slider fitter, paired online batches and
  serial/parallel evaluations. See 02_slider_prior/VALIDATION_top_eqtl_daarem.txt.
  These are implementation checks, not a large statistical recovery benchmark.
  Older validation_100genes results used earlier settings. Source again for
  the new comparison. Script backups are under 02_slider_prior/archive/.
  01_gaussian_mixture/compare_squarem_minibatch.R is unchanged: Source it for
  the original full-data versus minibatch SQUAREM Gaussian-mixture comparison.

References
  DAAREM: https://cran.r-project.org/package=daarem
  SQUAREM: https://www.jstatsoft.org/article/view/v092i07
  Online EM: https://arxiv.org/abs/0712.4273
