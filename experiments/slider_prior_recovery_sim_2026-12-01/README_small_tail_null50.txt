50% NULL-GENE SENSITIVITY EXPERIMENT

RStudio: open run_small_tail_filters_null50.R and click Source.
RCC shell: Rscript run_small_tail_filters_null50.R
Keep it beside the supporting scripts and fast_slider.cpp from the bundle.
Dependencies and the fitting method are described in README_small_tail_filters.txt.

This changes the previous experiment from 20% to exactly 50% null genes:
9,000 of 18,000 genes have no causal SNP and phenotype noise variance one.
The other 9,000 genes still have 1-4 causal SNPs and 15-25% total genetic PVE.
The sample size (500), candidate SNP count (100 independent SNPs), slider prior,
seeds, variance estimation, filtering and optimizers are unchanged.
The generating slider prior has 97% mass on its four-point central plateau,
0.1% at each endpoint, and strictly positive mass at all 17 grid points.
The 50% null IDs include the original 20% null IDs; unchanged genes preserve
their original genotypes, phenotypes and causal draws. This was checked.

Null genes are not the same as additive causal effects with delta=0. Neither
does 50% truly null genes enforce 50% of genes having zero detected credible
sets. Credible-set detection is an inference result and is not calibrated in
this simulation. The provided RCC log reports passage of an additive p-value
filter; it does not report credible-set counts or identify true null genes.

All genes, p<1e-2, p<1e-4 and p<1e-6 are analyzed separately. Keep means strictly
below the threshold, using the minimum nominal additive p-value across SNPs.
Both unrestricted NPMLE and discrete asymmetric unimodal-at-zero priors are
fit to L1 likelihoods and to frozen L4 partial-residual likelihoods. There are
no minibatch prior updates. As in the preceding simulation, no pseudocounts
are used; the fixed L4 starting priors have a 0.001 probability floor. These
simulation settings are distinct from the pasted real-data bootstrap call
with two zero pseudocounts and 20 gene-bootstrap replicates.

Output: results_small_tail_pfilters_null50 beside the scripts. Previous 20%
results are kept in results_small_tail_pfilters and are not overwritten.
Checkpoint/resume behavior is inherited from the preceding experiment.
The main figures and tables have the same names in the new output directory.
compare_null_fractions.R additionally compares both completed scenarios; it
requires the two result directories to be present. It performs no gene fits.

To adjust workers or load without running:
  options(prior_recovery.null50_run=FALSE)
  source("run_small_tail_filters_null50.R")
  CONFIG$workers <- 12L
  result50 <- psf_run(CONFIG)
  options(prior_recovery.filter_report=FALSE)
  source("report_small_tail_filters.R")
  psf_report(CONFIG$output_dir)

Interpret comparisons within each scenario first: increasing the null fraction
also reduces the number of true causal effects available to estimate the prior.
These are single datasets with strong signals and independent SNPs. A change
in error between scenarios cannot be attributed solely to contamination by
null genes. The frozen refit is a conditional surrogate, not the full joint
multi-effect marginal-likelihood maximization.
