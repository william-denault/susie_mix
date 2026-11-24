Actual SuSiE slider L=1 -- independent cached-expression experiment
2026-11-19

Run directory:
/project2/mstephens/wdenault/susie_mix/experiments/slider_l1_initialization/run_susie_2026-11-19

The older run_2026-11-19 directory, its 2,116 completed custom-optimizer
fits, partial checkpoints, reports, and repair overlays stay where they
are. This bundle neither moves nor reads those fits. It never updates,
cancels or resumes the old run's jobs. All model fits in this new directory
are newly obtained with the actual package's SuSiE slider routine.

Upload and run on Midway3:
cd /home/wdenault &&
unzip -o slider_l1_susie_native_midway3_rcc_2026-11-19.zip &&
cd slider_l1_susie_native_midway3_2026-11-19 &&
bash start.sh &&
bash status.sh

Start submits a 16G, two-CPU preparation job. It validates/reuses the prior
private slider package library or builds the included pinned sources into
this run's own environment. It then checks and references the existing
expression cache, submits only three gene fits (A1BG, A1CF and C4B for the
current manifest), and produces reports/smoke. It DOES NOT launch the full
cohort automatically. Package builds and cache validation can take time;
during this stage only the preparation job is visible.

After status reports SMOKE_PASS.json:
bash check_smoke.sh

This verifies report checksums, run/environment identities, convergence,
estimated variances, and all tissue likelihood matrices. Eligible tissues
must have a converged native fit; QC skips are counted explicitly. No
standalone-optimizer gradient criterion is used. Inspect also:
  reports/smoke/summary/gene_summary.csv
  reports/smoke/likelihoods/tissue_index.csv
  reports/smoke/likelihoods/tissues/tissue_*.rds

Only after reviewing the smoke test, launch all 18,263 genes:
bash check_smoke.sh && bash launch_full.sh && bash status.sh

The three NEW native smoke fits are reused; 18,260 genes remain if the
manifest contains 18,263 genes. launch_full.sh refuses a missing, changed,
or failed smoke report. Full results use reports/full with the same layout.
resume.sh restarts this run's interrupted orchestration and preserves its
completed native fits/checkpoints. The old run is never a resume source.

Model and export
----------------
Every eligible gene/tissue calls susieRSlidePrior::susie(X,y,L=1L) with
estimate_residual_variance=TRUE, estimate_prior_variance=TRUE,
estimate_prior_method="EM", standardize=FALSE, intercept=TRUE,
uniform SNP weights, delta_grid=seq(-1,1,length.out=17), uniform delta
weights, min_obs=0, null_weight=0, max_iter=5000, tol=1e-5.

The fit must report converged with finite ELBO, V>=0 and sigma2>0. An
unconverged fit is checkpointed for a warm retry; it is never accepted
because the iteration limit was reached. Accepted variances are frozen
for all 17 exported columns. For each delta, integrate the Gaussian effect
coefficient and average the likelihood over ALL retained SNPs using their
uniform prior weights. Do not use a selected SNP or posterior SNP weights.
The exported log_BF, log_L, and numerically row-rescaled L are all retained.
The L matrix has one gene per row and 17 slider values per column; row
scaling does not change the mixsqp mixture-weight estimate.

min_obs=0 preserves the initialization scan's use of all deltas, including
rare genotype classes. This is distinct from the larger-L production
SuSiE scan's forced-additive rule; the original initialization-scan QC and
phenotype transformations are retained exactly. QC: complete hard calls,
MAF>5%, HWE p>=1e-8, global minor-allele orientation, cis +/-500kb, >=50
matched tissue samples, tissue minor-allele count>=5 and variable genotype.
The cache is initialization_attempt/inputs, read-only. No association
threshold is applied. Metadata contains min_p_additive for optional later
filtering (gene minimum p-value, not a multiple-testing correction).

reports/*/summary/gene_summary.csv contains fit_method, fit_converged,
fit_niter, fit_elbo, fitted sigma2/V, sample/SNP counts and QC status.
Per-tissue checkpoints retain convergence diagnostics. The report rejects
non-native or unconverged fitted rows. V=0 gives an uninformative flat row;
such rows are retained and counted.

Downstream R example (after the full report exists):
root <- "/project2/mstephens/wdenault/susie_mix/experiments/slider_l1_initialization/run_susie_2026-11-19"
source(file.path(root,"code/fit_mixsqp.R"))
fit_l1_prior(file.path(root,"reports/full/likelihoods"),
  outdir=file.path(root,"mixsqp/all_genes"))
# Optional p_cutoff is supported by fit_l1_prior/read_l1_likelihoods.
# See likelihood_helpers.R; use the rescaled L matrix directly with mixsqp.

Scheduling and launcher
-----------------------
pi-dfreedman account, caslake partition. One gene per task, 24G; one retry
at 48G. PLINK workspaces 18432/36864 MiB. Controller: 4G, poll every 60 s,
queue cap 998 gene tasks and 1000 total user jobs, including held/pending
tasks. Actual running parallelism is determined by Slurm. Arrays contain
at most 100 one-gene tasks. Five exhausted genes stop full submissions for
inspection. Workers already submitted are not cancelled.

The batch launcher resolves runtime.py from the absolute run root passed
by sbatch, not from BASH_SOURCE; it works after Slurm copies the script.
start/status/resume/launch_full/check_smoke wrappers are interactive entry
points. Do not submit these wrappers themselves with sbatch.

Progress:
bash status.sh
cat /project2/mstephens/wdenault/susie_mix/experiments/slider_l1_initialization/run_susie_2026-11-19/full_heartbeat.json

See VALIDATION.txt for local tests. Real RCC smoke completion is required
before full launch; no claim of running the three real genes locally.
