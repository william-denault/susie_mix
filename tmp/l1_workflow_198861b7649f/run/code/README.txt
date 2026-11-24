SuSiE slider L=1 resume bundle -- 2026-11-19

This repair uses susieRSlidePrior::susie(L=1), estimating effect and residual
variances with the same EM updates used by the larger-L slider workflow.
The separate joint variance optimizer is not called. The 17 likelihoods
are calculated once at the converged fit's variances, averaged over all
QC-passing SNPs, for the later gene-by-tissue mixsqp analysis.

Upload the ZIP to Midway3, then:
  cd /home/wdenault
  unzip -o slider_l1_susie_resume_midway3_rcc_2026-11-19.zip
  cd slider_l1_susie_resume_midway3_2026-11-19
  bash start.sh
  bash status.sh

Existing run directory, unchanged:
  /project2/mstephens/wdenault/susie_mix/experiments/slider_l1_initialization/run_2026-11-19
New code/environment/audit folder inside that run:
  repairs/l1_susie_resume_2026-11-19

start.sh requires the original run's jobs to be terminal and its smoke test
to have passed. It never cancels/requeues/releases a job. It validates and
reuses every completed gene, including completions after the old heartbeat
stopped. Partial tissue checkpoints are retained and reused too. It does
not rewrite the original config, code, completion receipts or smoke report.
Original failure/job records are retained. The blocking controller error
is archived. All unfinished genes get up to two new SuSiE attempts (24G,
then 48G), recorded separately from the original attempts. The existing
five-exhausted-failure stop remains in place for the new attempt generation.
Running start.sh again does not reset this new retry budget.

An initial 16G/two-CPU caslake job checks the slider environment and runs a
small synthetic L=1 fit. It first tries the existing validated private
Midway3 library. If unavailable, it builds the bundled pinned source
archives into this repair's own library, without network downloads or
changes to user/shared libraries. Gene jobs begin automatically only after
this succeeds. R/4.2.0 and gsl are loaded as in the previous package bundle.
The original module data.table is loaded before the private slider library,
preserving the cache's preprocessing version.

Scientific settings: uniform 17-point delta prior; uniform SNP prior;
L=1; standardize=FALSE; intercept=TRUE; estimate_prior_method='EM'; both
variance-estimation flags TRUE; max_iter=5000; tol=1e-5. No extra gradient
gate or multistart optimization. Unconverged fits are not exported; they
are saved for a warm retry with another 5000 iterations.
min_obs=0 preserves the INITIALIZATION SCAN model: rare genotype classes
are flagged rather than forced to delta=0. This differs from the larger-L
EM's min_obs=5 convention, while retaining exactly the original scan QC.
MAF/HWE/sample-size/MAC/cis-window/expression processing are unchanged.

The already completed direct-ML fits remain valid likelihood rows for their
stored variances. They are retained as requested and identified in the final
report as fit_method='legacy_L1_direct_ML'. New rows are identified as
fit_method='susie_slider_L1_EM', with convergence, iteration count and ELBO
diagnostics. The variance-fitting algorithms can give different nuisance
estimates; preservation does not mean they were all fitted by the same code.
Zero fitted effect variance gives a flat likelihood row, retained as before.

Progress:
  bash status.sh
  cat /project2/mstephens/wdenault/susie_mix/experiments/slider_l1_initialization/run_2026-11-19/full_heartbeat.json

Recovery after an interruption:
  bash resume.sh
Use THIS bundle's start/status/resume commands after installing the repair.

Account pi-dfreedman, partition caslake, one CPU/24G per gene, 48G retry.
Controller polls every 60 seconds, with up to 998 queued/running workers
and 1000 all-user slots. Slurm determines actual running concurrency.
The same report location is produced automatically after completion:
  reports/full/summary/gene_summary.csv (and .rds)
  reports/full/likelihoods/tissue_index.csv
  reports/full/likelihoods/tissues/tissue_001.rds (one per tissue)
The L/log_L/log_BF fields and optional p-value filtering remain compatible
with the original fit_mixsqp.R and likelihood_helpers.R.
