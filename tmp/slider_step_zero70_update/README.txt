SQUAREM and online-EM experiments
================================

Open 02_slider_prior/compare_slider_em_squarem.R in RStudio and click Source.
It is one self-contained R script. SETTINGS at the top already contains the
requested design. Your existing susieRSlidePrior >= 0.3.0 package is required.
No additional packages need installing for online EM or the plots.

The new comparison
  Gene count from SETTINGS$n_genes; 100 SNPs per gene; 500 individuals.
  Your current setting is 0.40 (40%); the earlier comparison used 0.20 (20%).
  Four distinct causal SNPs per gene, with independently sampled slider values.
  Original 17-point grid: seq(-1, 1, length.out=17).
  Original coding: x + delta * I(x == 1).

  TRUE PRIOR: probability exactly 0.50 at delta=0. For nonzero points the other
  0.50 is distributed proportionally to 1-abs(delta), symmetrically. These
  triangular tails reach zero at delta=-1 and +1. The observed frequencies in
  the 4*n_genes simulated causal effects fluctuate around this generating prior;
  both the true probabilities and realized frequencies are saved and plotted.

  START 1, uniform: 1/17 at every point.
  START 2, step with a zero spike: probability 0.70 at delta=0, controlled by
  SETTINGS$step_probability_at_zero. The remaining 0.30 preserves the original
  step shape away from zero. With step_half_width=0.25, the four nonzero points
  inside [-0.25,0.25] each receive 1/30 (3.3333%); the twelve outer points each
  receive 1/72 (1.3889%). Nonzero central points remain 2.4 times as high as
  outer points. The total central-band mass is 5/6, and each tail has mass 1/12.
  The true prior still has probability 0.50 at zero; this start is above it.

  START 3, near truth: 0.90 * true_prior + 0.10 * uniform_prior. Its zero-point
  probability is 0.4558824 when the true zero-point probability is 0.50, and
  every grid point is positive. Change SETTINGS$near_truth_fraction to adjust
  closeness. This uses the population generating prior, not realized labels.
  It is a simulation diagnostic, unavailable when the true prior is unknown.

  EM, SQUAREM and online EM are EACH run from ALL starts: nine fits in total.
  All nine use exactly the same simulated genes and the same frozen, shared
  gene-level initialization. The three online runs also use identical sampled
  batches, controlled by online_seed.

Online EM and comparison accounting
  Minibatches contain genes: online_batch_size=10 by default.
  Each sampled gene is fitted at the current slider prior. The algorithm
  averages unnormalized posterior counts per gene using
    s_new = (1-rho) * s_old + rho * batch_counts / batch_size
  and sets the new prior to s_new / sum(s_new).
  The learning rate decreases with the batch-update index; rho0, offset and
  decay are editable in SETTINGS. Batch-normalized prior vectors are not
  averaged, because batches can contain different active posterior mass.

  The unchanged full-data EM update normalizes pooled delta_prior_counts.
  SQUAREM accelerates that map with feasibility and ELBO safeguards.
  Forced-additive SNPs, null columns and V=0 effects supply no slider counts.
  There is no credible-set filtering or pseudocount. Gaussian prior variances
  and residual variance are estimated inside each gene as in the original EM.
  These are variational gene fits: the objective is a sum of gene ELBOs, not
  exact marginal likelihood. Online updates need not increase it monotonically.

  max_evaluations=40 gives EACH run a maximum of 40*n_genes gene fits.
  Online full-data monitoring and final scoring are INCLUDED in that budget.
  Monitoring does not update the online sufficient statistics or select the
  best iterate. Full-data ELBO and EM-map residuals are compared at diagnostics.
  For EM/SQUAREM, all trial/backtracking/stabilization calls count toward work.
  Common initialization and worker setup are reported separately.
  status=evaluation_budget is not a convergence claim. Raise max_evaluations
  for a longer run. The three starts add comparisons, so nine fits take longer
  than the previous two-method experiment.

Running and viewing
  Click Source in RStudio. Four local R workers are started and closed
  automatically; set workers=1 for sequential execution.
  Each run gets a separate timestamped subfolder of results_triangular_online
  beside the script (or under getwd() when you paste and run the code directly).
  The full path is printed. This keeps old results and prevents mixing new
  simulated inputs with previous comparison files while a run is in progress.
  The previous two-method script is archived under
  02_slider_prior/archive/before_triangular_online/.

  comparison.png: starting priors, fitted priors by start, and objective curves.
  convergence.png: objective versus work/time, full-data residual, and L1 error.
  To redraw in RStudio without refitting:
    plot_slider_comparison(slider_comparison)
    plot_slider_comparison(slider_comparison, view="convergence")
  The script attempts on-screen plotting and always saves both PNGs.

  prior_definitions.csv stores true, realized and all three starting priors.
  priors.csv stores all nine final probability vectors.
  summary.csv, history.csv and weight_history.csv compare methods and starts.
  online_batches.csv records all three paired batch sequences and learning rates.
  causal_snps.csv and gene_summary.csv describe the generated data and PVE.
  simulated_genes.rds and comparison.rds retain data, configuration and results.
  Individual *_fit.rds files checkpoint each completed method/start combination.

Simulation details
  SNPs are independent HWE hard calls with generating MAFs from 0.20 to 0.45,
  conditioned on at least five observations in every genotype class.
  Causal predictors have equal individual signal variances. Their combined
  signal is rescaled to variance SETTINGS$pve and independent noise has
  theoretical variance 1-SETTINGS$pve. Sample phenotype variance varies; PVE
  refers to the combined genetic signal. The default fit_L=4 uses the known
  number of effects in this small
  experiment; change it to 10 for the production EM's upper bound.
  All 100 SNPs are fitted. Causal identities are never supplied to the fitter.
  True prior weights are used to construct the near-truth initialization and
  assess recovery; they do not enter subsequent updates or stopping decisions.

Validation
  Optional checks: source("02_slider_prior/tests/test_slider_experiment.R").
  Tests cover prior masses and boundaries, stochastic count averaging, paired
  batches, monitoring isolation, exact SQUAREM fixed points, work accounting,
  real serial/parallel gene subsets, and all nine method/start combinations.
  validation_100genes contains a separate short 10-pass check on 100 genes;
  this is a validation run, not a converged estimate or the default 40-pass run.
  Those saved validation fits used the earlier [-0.5,0.5] starting band.
  Click Source to regenerate the comparisons with the new high central plateau.

Previous Gaussian-mixture example
  01_gaussian_mixture/compare_squarem_minibatch.R is unchanged. Open it and click
  Source for the original full-data versus minibatch SQUAREM mixture comparison.

References
  SQUAREM: https://www.jstatsoft.org/article/view/v092i07
  Online EM: https://arxiv.org/abs/0712.4273
