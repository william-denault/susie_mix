Slider-prior experiments: EM, SQUAREM, DAAREM and online EM
========================================================

Open 02_slider_prior/compare_slider_em_squarem.R in RStudio and click Source.
It remains one self-contained R script; edit SETTINGS at the top.
Requires your original susieRSlidePrior >= 0.3.0 package. If missing, the CRAN
daarem and mixsqp packages are installed on first use (internet required). Set
install_missing_packages=FALSE to manage these installations yourself:
  install.packages(c("daarem", "mixsqp"))
No SQUAREM or plotting package is required.

Current design and starts
  Preserved settings: 1000 genes, 100 SNPs per gene, 500 individuals, 40% target
  total PVE, four causal SNPs and four workers. Original 17-point slider grid:
  seq(-1, 1, length.out=17), with coding x + delta * I(x == 1).
  Four distinct causal SNPs per gene draw slider values independently from
  the true prior. Its zero probability is 0.50; the other 0.50 is distributed
  over nonzero points proportionally to 1-abs(delta), reaching zero at +/-1.
  Both true probabilities and realized causal frequencies are saved/plotted.

  near_truth: near_truth_fraction * true_prior + (1-near_truth_fraction)/17.
    With fraction=0.90, zero mass is 0.4558824. This uses the population truth
    and is a simulation diagnostic unavailable when the true prior is unknown.
  top_eqtl: empirical-Bayes mixture proportions estimated by mixsqp from the
    likelihood matrix for one top eQTL per gene, used directly (below).

  Defaults run four methods from these two starts: EIGHT fits on identical data
  and frozen shared gene initialization. Online runs use identical batches.
  Uniform and step starts have been removed from the comparison. SETTINGS:
    starts = c("near_truth", "top_eqtl"),
    methods = c("EM", "SQUAREM", "DAAREM", "Online EM"),
  For only the empirical-Bayes start, use starts="top_eqtl". You can select
  fewer methods too. Uniform weights are still used for shared nuisance-fit
  calibration; that does not add a uniform-start comparison run.

Top-eQTL empirical Bayes: likelihood matrix -> mixsqp
  Rank every SNP in each gene by squared marginal additive correlation with y,
  including an intercept, and select the strongest. No causal labels or true
  prior weights enter selection or estimation. No significance cutoff is used.
  Fit this one SNP with L=1 and a uniform slider prior to calibrate coefficient
  prior variance and residual variance once. Freeze those nuisance estimates
  and record L_ij, the likelihood for eQTL i under slider value j, with its
  Gaussian coefficient integrated out. Each selected eQTL supplies one row;
  the 17 slider values supply the columns. mixsqp estimates proportions pi_j:
    maximize sum_i log(sum_j L_ij * pi_j)
    subject to pi_j >= 0 and sum_j pi_j = 1.
  No posterior means or histograms enter this optimization.
  The returned proportions are the top_eqtl starting prior, directly:
  NO uniform blending, pseudocount or probability floor is added to them.
  Forced-additive or zero-variance effects are excluded from the evidence pool.

  Model: center y, x and h=I(x==1); z_j=x+delta_j*h, beta~N(0,V).
  L_ij = N(y_i; 0, sigma_i^2*I + V_i*z_ij*z_ij'). V_i and sigma_i^2 come from
  the one-SNP uniform-prior fit and remain fixed across j and during mixsqp.
  This is a plug-in empirical-Bayes estimate conditional on those estimates.
  The complete matrix is saved as log L_ij to avoid floating-point underflow;
  the call is mixsqp::mixsqp(log_L, log=TRUE). Row-specific constants do not
  affect the estimated proportions. The cached log Bayes-factor matrix is
  equivalent for this optimization, and is retained in the RDS as well.
  The optimization uses the full matrix (no low-rank approximation) and its
  returned simplex/KKT conditions are checked independently, including at zeros.
  top_eqtl_history.csv contains mixsqp's internal progress diagnostics; its
  intermediate solver objective is not a full-model ELBO trajectory.

  Exact zero weights in this starting prior remain zero during the later EM,
  SQUAREM, DAAREM and online-EM comparisons. Thus these subsequent fits search
  only the support selected by mixsqp. This is the consequence of using the
  unsmoothed empirical-Bayes proportions directly as requested.

  This requires one single-SNP fit per gene; subsequent initializer iterations
  do not refit genes. Additive SNP selection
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
  objective checks. Parameters are log-ratios on the initial prior's positive
  support, keeping proposals valid and preserving exact zero weights. If the
  zero-point probability is absent, a positive reference is used. The objective
  supplied to DAAREM is the summed ELBO, which the package MAXIMIZES. A machine
  floor prevents log(0)/underflow within that support; it adds no new support.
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
  top_eqtl_prior.csv: mixsqp proportions and starting weights (identical).
  top_eqtl_log_likelihoods.csv: gene/SNP identifiers and the 17 log L_ij values.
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
  repository root. Tests cover all eight small comparisons, known mixture
  optima, row-scaling invariance, boundary KKT conditions, independent Gaussian
  densities, likelihoods versus the original slider fitter, zero-support
  DAAREM, budgets, paired online batches and serial/parallel evaluations.
  See 02_slider_prior/VALIDATION_top_eqtl_mixsqp.txt for this update.
  These are implementation checks, not a large statistical recovery benchmark.
  Older validation_100genes results used earlier settings. Source again for
  the new comparison. Script backups are under 02_slider_prior/archive/.
  01_gaussian_mixture/compare_squarem_minibatch.R is unchanged: Source it for
  the original full-data versus minibatch SQUAREM Gaussian-mixture comparison.

References
  mixsqp: https://stephenslab.github.io/mixsqp/
  DAAREM: https://cran.r-project.org/package=daarem
  SQUAREM: https://www.jstatsoft.org/article/view/v092i07
  Online EM: https://arxiv.org/abs/0712.4273
