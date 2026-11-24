L=1 slider-prior initialization experiment -- 2026-11-19

This directory contains the source, tests, and uploadable bundle for a new
experiment. Existing lead-SNP scans and EM runs are not changed.

Run on Midway3:
  cd /home/wdenault
  unzip -o slider_l1_initialization_midway3_rcc_2026-11-19.zip
  cd slider_l1_initialization_midway3_2026-11-19
  bash start.sh
  bash status.sh

start.sh only prepares the cache references and runs three smoke genes.
It does NOT enable the full scan. After SMOKE_PASS.json and reviewing the
reports/smoke outputs, the separate full-scan command is:
  bash launch_full.sh

Remote experiment directory:
  /project2/mstephens/wdenault/susie_mix/experiments/slider_l1_initialization/run_2026-11-19
Read-only expression cache:
  /project2/mstephens/wdenault/susie_mix/initialization_attempt/inputs

Model
-----
For each gene/tissue, one unknown causal SNP and one unknown slider value are
assumed (SuSiE L=1 / single-effect regression). The beta coefficient is
integrated under N(0,V). Causal-SNP probabilities are uniform over the SNPs
passing that gene/tissue's QC. Delta has the uniform 17-point prior during
nuisance estimation. V and residual variance sigma2 are estimated jointly by
multi-start optimization of the exact SNP/delta-marginalized Gaussian
likelihood. V=0 with its optimized residual variance is an explicit boundary
candidate. The winning variances are frozen before exporting the 17 columns.

The implementation evaluates the analytic L=1 likelihood directly; it does
not require the custom compiled susieRSlidePrior package on the cluster.
Interior variance fits require optimizer convergence and a checked gradient.
Only after these checks pass are the frozen-variance likelihoods exported.
Unresolved optimization failures are retried and reported as failures, not
accepted as valid likelihood rows.
The multi-start search reduces local-optimum risk but is not a proof of a
global optimum. Nuisance candidates and convergence diagnostics are retained
in each gene checkpoint. Optimizer bounds and model are in l1_core.R.

Output column k is log A_gk = log(sum_j a_gj*m_gjk). It is a prior-weighted
SNP likelihood average, not a selected lead SNP or a posterior-PIP-weighted
average. One gene contributes one row per tissue. V=0 gives a flat row, which
is retained and flagged rather than interpreted as an additive effect.

QC and data
-----------
The original scan's preprocessing code is copied byte-for-byte and reused:
MAF > 0.05 globally, HWE p >= 1e-8, complete 0/1/2 calls, minor-allele
orientation, cis window +/-500 kb, >=50 matched samples, tissue allele count
>=5 and variable genotype. Same expression normalization, sex adjustment,
and rank transforms. As in the previous univariate scan, low genotype-class
counts are flagged, not forced to delta=0. No association p-value filtering.
Expression counts/covariates/library sizes are reused without loading or
rebuilding the full expression matrix. Genotypes are re-extracted per gene;
the old two-lead output is insufficient to recover all-SNP likelihoods.
Input identities and checksums bind checkpoints to the frozen cache.

Execution
---------
pi-dfreedman / caslake; one CPU per job; R/4.2.0 with its existing data.table.
No R package is installed or shared library changed by the bundle.
Workers request 24G, retry once at 48G; PLINK workspaces are 18432 and
36864 MiB respectively, with the require option. Preparation 8G, controller
4G, report 16G. Smoke selects the first two ready genes plus the ready chr6
gene nearest 32 Mb (normally A1BG, A1CF, C4B).
The controller checks every 60 seconds, caps full-scan worker tasks at 998,
and counts all user jobs against 1000 slots. Actual running concurrency is
decided by Slurm. No existing jobs are cancelled, released, or requeued.
Three completed and validated smoke genes are required to enable the full
scan. The full scan reuses those three fits. Five exhausted failures stop
further submissions for inspection. resume.sh reconciles existing receipts
and resumes orchestration; it never resets exhausted retry counts.

Outputs
-------
  reports/smoke/summary/gene_summary.rds  (all 17 columns plus diagnostics)
  reports/smoke/summary/gene_summary.csv  (compact metadata)
  reports/smoke/likelihoods/tissue_index.csv
  reports/smoke/likelihoods/tissues/tissue_001.rds  (one matrix per tissue)
  reports/smoke/gene_validation.csv
  reports/smoke/validation.tsv
Full reports use reports/full instead. Unavailable gene/tissue rows remain
in the summary and audit. The matrix contains all valid rows, including V=0.
RDS matrices contain log_L, log_BF, row-scaled L, log_scale, log_null,
delta_grid, and aligned row_metadata. log_L is the natural-log density.
log_BF divides by the null with the SAME frozen sigma2. optimized_null_loglik
in metadata is a separate diagnostic using the null-optimal variance.

mixsqp
------
The bundle exports the matrices automatically but does not install or run
mixsqp in gene workers. fit_mixsqp.R provides an analysis function for an R
session with mixsqp and ggplot2 already installed. Default p_cutoff=NULL
retains all rows. An optional cutoff uses the minimum additive p-value over
all tested SNPs for that gene; this is a gene-level screen and does not
remove SNPs inside a retained gene's likelihood. Row weights are one.
The updated source fitter defaults to delta0_weight=10: a Dirichlet prior
with parameter 10 at delta=0 and 1 elsewhere, as in ashr's nullbiased prior.
It adds (delta0_weight-1)*log(w_delta0) to the summed log-likelihood, implemented
by one weighted pseudo-row. delta0_weight=2 adds one pseudo-count; 1 restores
unpenalized ML. KKT diagnostics include the penalty. Regularized output paths
include the strength, and CSV/RDS files record it. Flat-over-delta tissues
are flagged when their delta distribution is determined by regularization.
output/fit_l1_prior_regularized.R (relative to the repository root) is a
standalone copy for sourcing; previously built scan archives are unchanged.
The optional include_null=TRUE adds a null column at the same frozen sigma2;
it fits 18 weights and reports the 17 conditional-on-effect weights separately.
The penalty targets the joint delta=0 EFFECT weight, not the explicit null;
it can therefore also change the total fitted effect probability. It does
not impose symmetry, unimodality, or an exactly zero prior mean.
All-null/near-all-null fitted mixtures are flagged rather than divided by zero.
Smoke matrices have only three genes; they validate plumbing and are too small
to judge a tissue's population prior. Prior fitting is a separate analysis.

References:
https://pmc.ncbi.nlm.nih.gov/articles/PMC10201948/ (single-effect regression)
https://stephenslab.github.io/mixsqp/reference/mixsqp.html
https://www.cog-genomics.org/plink/2.0/other#memory
