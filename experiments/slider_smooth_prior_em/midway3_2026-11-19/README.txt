Smooth-prior online SuSiE slider EM -- Midway3 -- 2026-11-19

Run on Midway3 after uploading the ZIP to /home/wdenault:
cd /home/wdenault &&
unzip -o slider_smooth_prior_em_midway3_rcc_2026-11-19.zip &&
cd slider_smooth_prior_em_midway3_2026-11-19 &&
bash start.sh && bash status.sh

Independent results and runtime:
/project2/mstephens/wdenault/susie_mix/results_slide_prior_smooth_em_2026-11-19

Starting prior
The exact saved comparison is:
/project2/mstephens/wdenault/susie_mix/experiments/slider_l1_initialization/run_susie_2026-11-19/density_comparison/p_lt_1e-02_20261119_142307/density_comparison.rds
The installer freezes a copy and its SHA256. Preparation requires p_cutoff=0.01
and an accepted Smooth fit for every tissue. It uses fitted_mass, before the
old 5% initialization blend, and computes 0.8*fitted_mass + 0.2/17.
Each 17-point prior sums to one and has minimum >=1/85 (1.17647%).
It does not read the user's later floor_divisor=2 exploratory matrix.
See initial_priors.csv, delta_grid.csv and initial_prior_audit.csv.
The 20% blend is applied once, at initialization. No floor/pseudocount is added
to later EM updates. The p cutoff selects the starting-density analysis only;
all 18,263 cached genes enter each EM pass, without an association screen.

Scientific model
Actual susieRSlidePrior::susie(L=10), matching the original SuSiE scan:
script/scan_tissue_attempt/workhorse.R sets L=10, and scan_a_gene.R and
write_job.R call run_susie_gene without overriding L. The prior production
slider EM also used L=10.
Estimate residual and effect-prior variances with estimate_prior_method=EM;
standardize=FALSE, min_obs=5, min_abs_corr=0.5, tol=1e-5, max_iter=5000.
Use the original 17-point delta grid and frozen tissue priors within a batch.
The L=1 fits themselves are not reused as L=10 fits. Pass 000 starts cold;
later passes warm-start each gene from this run's preceding-pass fit.
An unconverged fit is checkpointed for retry and cannot contribute counts.

Cached preparation uses the proven initialization-scan phenotype transforms
and QC: cis +/-500kb; complete hard calls; global MAF>0.05; HWE p>=1e-8;
minor-allele orientation; >=50 tissue samples; tissue minor-allele count>=5;
nonconstant genotype. The production model's min_obs=5 forced-additive rule
is retained. The unchanged spe_fit_counts helper excludes forced-additive
SNPs, null columns and components with V=0 from slider-prior counts.

Four iterations means FOUR COMPLETE PASSES, numbered iteration_000..003.
Each pass has 61 randomized balanced batches: 24 of 300 genes and 37 of 299.
Every gene occurs exactly once per pass. There are 244 prior updates and
73,052 gene-pass tasks in total. The frozen random seed is 20261119.
There is no full-cohort fixed-prior initialization scan.

Rho=0.8 for every minibatch. With C the summed posterior counts and n the
batch's actual gene count: S_new = 0.2*S_old + 0.8*C/n; normalize S_new within
each tissue to get the new prior. An all-zero row retains its previous prior.
For the first batch, initialize S_old with the initial prior times that
batch's mean total count, matching the earlier online EM's initialization.
This makes its first informative update 20% starting prior + 80% batch counts
normalized within tissue. The sufficient-statistic state carries across passes.

Launch and scheduling
start.sh submits a 16G preparation job that validates the existing package
library/cache and computes the initial prior table. No package is installed.
The controller then runs the FIRST THREE genes of batch 1 as an automatic
preflight. On success, it submits the rest of that batch and proceeds through
all four passes without another launch command. The three fits are reused.
It refuses to proceed if all three have no fitted tissues.

pi-dfreedman account, caslake partition; one CPU per task.
Workers: 24G, with one 48G retry. PLINK workspace: 18432/36864 MiB respectively.
Controller: 4G; preparation: 16G; allocations have 23-hour time limits.
Poll every 60 seconds, at most 300 worker tasks from the current batch and
1000 all-user active job slots (pending/held jobs also count). Slurm decides
how many actually run. The batch must finish before the prior is updated and
the next batch starts, so fewer than 300 running jobs near a batch end is normal.
Arrays have up to 100 tasks. Array logs share append-mode output/error files
to reduce file counts; messages identify stage, gene and tissue.
One dependent controller successor preserves orchestration across allocations.

Status and pause/resume
bash status.sh
cat /project2/mstephens/wdenault/susie_mix/results_slide_prior_smooth_em_2026-11-19/heartbeat.json
bash pause_after_batch.sh   # finish and commit this batch, then pause
bash resume.sh              # resume an interrupted or paused controller

Completed gene fits are checksum-verified and reused. Interrupted tissue fits
are retained within the gene checkpoint. An incomplete batch never updates
the prior. Durable COMMIT.json records allow recovery after an interruption
between committing an update and publishing STATE.json/history tables.
Unknown submission acknowledgements are reconciled against Slurm/receipts;
they are never blindly resubmitted. No job is cancelled, requeued or released.
If a gene exhausts both attempts, the batch stops with its results preserved;
inspect ERROR.json, batch failures.json and errors/ before diagnosing/resuming.
resume.sh does not reset an exhausted gene's retry budget.

Files retained
iteration_000..003/results/gene_XXXXXX.rds: one checkpoint/full fit per gene.
iteration_000..003/completed/gene_XXXXXX.json: validated counts and provenance.
iteration_000..003/batches/batch_XXX/: input priors, manifest and committed update.
iteration_000..003/priors.csv: the prior entering that pass.
iteration_000..003/latest_priors.csv: latest committed prior in that pass.
Root prior_history.csv, prior_history_long.csv, iteration_summary.csv,
latest_priors.csv and DONE.json summarize all progress.
Gene names and cache indices are in inputs/genes.csv. Counts of raw RDS files
can include partial checkpoints; use heartbeat.json for completed-gene counts.

Plot in RStudio:
root <- '/project2/mstephens/wdenault/susie_mix/results_slide_prior_smooth_em_2026-11-19'
source(file.path(root,'code/plot_progress.R'))
plot_smooth_em(root)

The original EM folders, L=1 results, other jobs, expression cache and installed
libraries are only read, never modified. Keep initialization_attempt/inputs
and run_susie_2026-11-19/environment available: this run references those
cached inputs and the already validated private Midway3 package library.
All four new iteration folders and resumable fits are retained.

See VALIDATION.txt for local checks and their limits.
