SQUAREM and minibatch experiments
===============================

Open either R script below directly in RStudio and click Source.
The simulation settings are already filled in. Edit SETTINGS only if desired.
The .Rproj file is optional, for opening the whole folder as an RStudio project.
Each example is a single script. Neither script needs to source the other.
Plots appear in the Plots pane and are saved to the example's results folder.
Included slider results are from the earlier 50-gene run. Source regenerates
them with the current settings; rerunning overwrites that example's
results only. The original project and its scientific analysis are untouched.

01_gaussian_mixture/compare_squarem_minibatch.R
  The previous five-component Gaussian-mixture example, using only base R.
  Compares full-data SQUAREM with the experimental damped minibatch adaptation.
  Default: 20,000 observations, minibatches of 1,000.

02_slider_prior/compare_slider_em_squarem.R
  New genetic simulation comparing ordinary outer EM with safeguarded SQUAREM
  for the SAME 17 slider-prior probabilities shared across all genes.
  Requires the original susieRSlidePrior >= 0.3.0 package already used by the
  tissue-specific EM workflow. It does not require the SQUAREM R package.
  If the slider package is outside RStudio's library paths, set extra_library
  in SETTINGS to the directory containing the susieRSlidePrior package folder.
  Default workers=4 uses base R's parallel package to fit independent genes.
  Set workers=1 for sequential execution. Worker processes are closed at the
  end of the run (including on error); no external parallel package is needed.

  Generating model:
    - 100 independently simulated genes;
    - 500 individuals and 100 SNPs per gene;
    - independent HWE SNPs with generating MAFs from 0.20 to 0.45;
    - genotype-class counts conditioned to be at least 5;
    - 4 distinct causal SNPs: 2 additive, 1 dominant, 1 partial recessive;
    - original coding x + delta * I(x == 1);
    - deltas 0, 0, 1, -0.5;
    - true prior: 0.50 at delta=0, 0.25 at delta=1, 0.25 at delta=-0.5;
    - original grid seq(-1, 1, length.out=17), including the point at zero;
    - 20% TOTAL target PVE per gene, not per SNP.

  The four standardized causal predictors have equal individual signal
  variances. Their combined signal is rescaled to sample variance 0.20, and
  independent Gaussian noise has theoretical variance 0.80. Sample covariances
  mean the four individual variances do not sum exactly to 0.20. Sample noise
  and phenotype variances vary; gene_summary.csv reports these quantities.

  Fitting model:
    All 100 raw SNPs are supplied to susieRSlidePrior::susie. Causal identities,
    generating deltas and true prior weights are never supplied to the fitter.
    The small default uses L=4 (the known effect count). Set fit_L=10 to use the
    original tissue EM's upper bound. Gaussian coefficient variances and the
    residual variance are estimated within each gene; standardize=FALSE and
    estimate_prior_method="EM" match the original slider-prior EM workflow.
    That inner EM setting estimates Gaussian variances, not slider weights.

    The outer M-step sums delta_prior_counts across all active effects and all
    genes, then normalizes. There is no credible-set filter or pseudocount.
    Forced-additive SNPs, null columns and zero-variance effects are excluded
    from those counts, matching the original implementation.

  Comparing optimizers:
    Both methods start at a uniform prior. Gene-level fits at that uniform
    prior provide a shared, FROZEN initialization for every subsequent call.
    This differs from sequentially updating warm starts in the production EM:
    it makes the prior-to-posterior-count map deterministic for SQUAREM.
    Inner fits are reoptimized at every trial prior, using the original 1e-5
    ELBO tolerance and an extended 2,000-iteration limit for weak effects.
    Negative extrapolated probabilities cause backtracking, not clipping.
    An extra EM step stabilizes accepted extrapolations. A check on the summed
    gene ELBOs safeguards each accepted step, with an explicit numerical
    tolerance. Nonconvex/finite-tolerance inner-fit stalls are reported.

    The objective is a variational ELBO, NOT exact marginal log likelihood.
    Both methods have the same small default budget of 40 full passes over the
    genes. ALL trial/backtracking/stabilization fits count toward that budget.
    Shared preparation and parallel-worker setup are reported separately. No minibatch
    optimizer is applied to the genetic example; the previous Gaussian example
    contains the requested full/minibatch comparison.
    status=evaluation_budget means the fit has not met prior_tol; increase
    max_evaluations (e.g., to 120 or more) for a longer run. Do not compare runtime alone if fit quality or
    convergence differs. With a finite number of genes, adjacent slider weights can be
    difficult to distinguish and estimated weights need not equal the truth.

  Outputs in 02_slider_prior/results:
    comparison.png       prior estimates and objective/convergence curves
    priors.csv           truth, EM and SQUAREM on the 17-point grid
    summary.csv          runtime, work, ELBO and convergence status
    history.csv          objective/residual history of accepted iterates
    weight_history.csv   all 17 weights at each recorded iterate
    causal_snps.csv       generating SNP identities, deltas and coefficients
    gene_summary.csv     genetic, noise and phenotype variance diagnostics
    simulated_genes.rds  raw genotype/phenotype data and generating metadata
    comparison.rds       all comparison results and settings
    em_fit.rds, squarem_fit.rds   individual optimizer results
    sessionInfo.txt      R and package versions used

  Validation (optional, from the experiments project directory):
    source("02_slider_prior/tests/test_slider_experiment.R")
  Tests check known SQUAREM fixed points, simulation dimensions and PVE,
  agreement with the joint slider posterior, deterministic repeated calls,
  normalized probabilities, objective safeguards and evaluation accounting.
