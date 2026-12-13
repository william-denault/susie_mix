SMALL POSITIVE TAILS, ADDITIVE-P-VALUE FILTERING, AND FROZEN PRIOR REFITS

RStudio entry point: run_small_tail_filters.R. Keep all source files together.
RCC: Rscript run_small_tail_filters.R
Requires susieRSlidePrior, mixsqp, ggplot2, Rcpp, RcppArmadillo and a C++ compiler.
The sufficient-statistic backend was validated against native susieRSlidePrior.
The local Windows launcher sets this machine's R library paths.

CONFIG is initialized through the base scripts. To change workers or output:
  options(prior_recovery.filter_run=FALSE)
  source("run_small_tail_filters.R")
  CONFIG$workers <- 12L
  CONFIG$output_dir <- "my_new_output_directory"
  small_tail_filter_result <- psf_run(CONFIG)
  options(prior_recovery.filter_report=FALSE)
  source("report_small_tail_filters.R")
  psf_report(CONFIG$output_dir)

There are NO online/minibatch prior updates in this experiment. File chunks of
300 genes only provide parallel scheduling and restart checkpoints. Each gene
is simulated deterministically from its ID and seed.

DESIGN
One tissue, 18,000 genes, 500 individuals and 100 independent candidate SNPs
per gene. Exactly 20% of genes are null. The remaining genes have 1-4 distinct
causal SNPs and 15-25% total genetic PVE. Allele frequencies range from .2 to
.45. There is no LD, covariate adjustment or selection by credible sets.
The generating genotype predictor is G + delta * I(G==1).
The 17-point slider grid runs from -1 to 1 in increments of .125.
True probabilities, in grid order:
 .001 .00125 .00175 .002 .0025 .0035 .006
 .2425 .2425 .2425 .2425
 .0035 .0025 .002 .00175 .00125 .001
All entries are positive. The four-point central plateau contains 97% of the
mass; the two endpoints each have 0.1%. The plateau includes zero but its mode
is not unique. This truth belongs to the fitted zero-mode family.

FILTER
For every gene, compute the minimum nominal two-sided additive t-test p-value
across its 100 SNPs, with an intercept and n-2 residual degrees of freedom.
Keep all genes, or keep p < 1e-2, p < 1e-4, p < 1e-6, separately.
The inequality is strict. A gene with p=1e-8 is included at all three cutoffs.
This minimum p is NOT a multiplicity-adjusted gene-level p-value.
Null/signal labels and causal SNPs are only used for simulation evaluation.

ESTIMATION
1. Fit L=1 under the uniform slider prior, estimating the effect variance V
   and residual variance sigma2. Then freeze them and save 17 likelihoods per
   gene. These L=1 fits are shared across all filtering analyses.
2. In each retained cohort, maximize sum_i log(sum_j pi_j L_ij) with mixsqp:
   (a) unrestricted NPMLE; (b) discrete unimodality with a mode at zero.
   For (b), pi increases up to zero and decreases afterwards. A mixture of
   discrete uniform distributions over all contiguous grid intervals that
   include zero enforces these constraints. The left and right sides can
   differ. This is a model of the 17 probabilities, not a continuous density
   plus a separately plotted atom. No pseudocounts are used in these fits.
3. For each cohort and each method, make a positive starting prior
       pi_start[j] = .001 + (1 - 17*.001) * pi_L1[j].
   Fit L=4 once per retained gene, with that tissue prior fixed throughout.
   Estimate gene-level variances and effect posteriors during this fit.
   The floor only applies to the starting prior, not to the final refits.
4. Freeze the final partial residual for each effect and its fitted variances.
   For active effects (V>0), reconstruct log L_ilj by integrating over the
   normal effect prior and averaging over the uniform SNP prior. Refit pi by
       max_pi sum_(i,l) log(sum_j pi_j L_ilj).
   This is a conditional likelihood surrogate: it is not the full joint
   multi-effect marginal likelihood and is not an EM update for that evidence.
   Both NPMLE and zero-mode refits use each frozen matrix. This gives matched
   starts and crossed starts without any extra gene refitting.

Main plots compare each frozen method with its matching L=1 initialization.
The starting-prior sensitivity plot also shows the crossed refits. All mixture
fits must pass a KKT optimality-gap check below 1e-6. All gene fits must converge
within 2,000 iterations; diagnostics flag those needing more than 200.

common_frozen_filter_control.R adds a cheap selection-only control: subset the
unfiltered fixed-prior L4 likelihood matrices by each p-value cutoff, then refit
both priors. This keeps gene fits identical across thresholds, isolating the
effect of selection from changes to the L=1 starting prior. It needs no new gene
fits. Its outputs are common_frozen_filter_control.rds/.csv and
common_vs_specific_start.csv. The main experiment uses a starting prior fitted
separately at each threshold.

OUTPUT AND RESTART
Default directory: results_small_tail_pfilters beside the source files.
It is separate from all previous experiments. Existing checkpoints are reused
only when the scientific configuration and package versions match. The output
directory's summary tables and plots are refreshed on a matching resume.
Changing the scientific configuration requires a new output directory.

result.rds: complete configuration, priors, selection, truth and diagnostics.
l1_likelihoods.rds: L=1 likelihoods and corresponding gene IDs.
frozen_likelihoods.rds: all frozen matrices with gene/effect row metadata and
  the fixed starting priors; enough to redo the tissue-prior optimizations.
gene_design_and_additive_p.csv, causal_effects.csv: simulation and filter audit.
cohorts.csv: retained genes, nulls, signal retention and realized tail counts.
metrics.csv: all 24 prior fits; main_comparison.csv: the 16 matched comparisons.
priors.csv: probabilities at every grid point; start_sensitivity.csv: distance
  between estimates from the two fixed starting priors.
checkpoints/: L1 and fixed multi-effect results for every 300-gene chunk.
filter_comparison.png: full-scale prior curves.
filter_comparison_tails.png: same estimates with vertical range 0 to 1.5%.
filter_recovery_error.png: total variation error against the generating prior.
frozen_start_sensitivity.png: both initializations for each frozen refit.
selected_causal_distribution.png: actual causal distribution after selection.
Plots use dots for fitted values below 1e-6 and triangles otherwise; probabilities
below 1e-6 are displayed at zero in the main plots but retained in saved data.

INTERPRETATION
Compare probability error against a common generating prior across thresholds;
do not compare raw likelihood sums across differently sized cohorts. Also
report error against the realized causal distribution among selected genes.
Same-phenotype p-value filtering is not accounted for in the likelihood, so
these selected-sample fits are not selection-corrected population MLEs.
Filtering can change the scientific target and favor effects detectable by an
additive test. This design has strong signals, independent SNPs and a true
zero-mode prior. It is one dataset, so it cannot establish a universally best
threshold. No bootstrap or simulation-replicate uncertainty is estimated.
