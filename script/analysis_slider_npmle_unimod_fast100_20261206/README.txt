GTEx NPMLE and unimodal-at-zero scans: 100-iteration rolling release
Release: 2026-12-06; tol=0.0001, max_iter=100, 300 fit jobs, 60-second refill.

INSTALL AND START ON RCC
Upload slider_npmle_unimod_fast100_rcc_2026-12-06.zip to your RCC home, then:

  cd /project2/mstephens/wdenault/susie_mix
  unzip -n ~/slider_npmle_unimod_fast100_rcc_2026-12-06.zip -d .
  sha256sum -c script/analysis_slider_npmle_unimod_fast100_20261206/SHA256SUMS.txt
  NS_MAX_JOBS=300 NS_USER_JOB_LIMIT=1000 NS_ANALYSIS_TASKS='1-8%2' bash job/submit_slider_npmle_unimod_fast100_20261206.sh start

This is a NEW run in separate code, job, results, summary, lock and scheduler
directories. The old slider_fit_npmle_unimod results and December 4 launchers
are preserved. Installation includes no results and does not cancel old jobs.
Old strict fits are not imported or treated as fits under the new settings:
all genes are refitted, keeping uniform tol=0.0001/max_iter=100 provenance.
Resume within this new run reuses completed genes and checkpointed tissues.
No existing results need to be deleted, moved or renamed.

ROLLING DISPATCH AND AUTOMATIC COMPARISONS
One job fits one gene under one method across its available tissues.
Both methods cover all 18,263 genes: 36,526 gene/method tasks in total.
The controller fills available slots every 60 seconds, up to 300 pending or
running fit jobs across BOTH methods combined. It does not wait for a batch.
The final gene is included. It uses no EM iterations or prior updates.

The fit-job target of 300, 60-second refill and total-user queue budget of
1000 match the earlier rolling scan's settings. The queue budget counts
unrelated jobs too and reserves one extra slot for controller handoff.
Slurm determines actual running capacity; these are application-side limits.
The controller submits a successor after about 21 hours with an afterany
dependency on itself. Submitted fit jobs keep running across handoffs.
You can disconnect after submission; no desktop session is required.

Once ALL genes in BOTH methods have completion receipts, the controller
submits a separate validation job. Only after validation succeeds does it
automatically submit and monitor all eight summary/comparison tasks, two at
a time. Tasks 1/2 provide each method's summaries and SuSiE 1.0 comparisons.
Tasks 3-8 cover all six pairs of NPMLE, unimodal, Smooth001 and EM025.
No second manual launch is needed for these comparisons.

Resources: pi-dfreedman / caslake; one CPU, 24 GiB and 23 hours per fit job;
8 GiB controller/check; 40 GiB analyses. R/4.2.0 and gsl are loaded.
All jobs limit BLAS/OpenMP threads to one. The bootstrap priors, L=10,
variance estimation, QC and cold-start policy are the same as December 4.
Auxiliary expression-plot regressions also use 100 iterations and tol=0.0001.
Iteration-capped finite fits remain explicitly converged=FALSE; numerical
failures block completion rather than silently passing as completed fits.

STATUS AND RESUME
  bash job/submit_slider_npmle_unimod_fast100_20261206.sh status
  bash job/submit_slider_npmle_unimod_fast100_20261206.sh resume
  bash job/submit_slider_npmle_unimod_fast100_20261206.sh pause

Status reports this run's live Slurm jobs, saved completion-receipt counts
per method, and the last controller snapshot. Reading status does not change
that snapshot's timestamp. Receipt counts do not revalidate file contents;
the completion check does. A result RDS can be a partial gene checkpoint.
The progress file can be stale after the controller exits: check live_jobs,
squeue and sacct as well as the saved phase/counts.

  cat slider_fit_npmle_unimod_fast100_20261206/scheduler/progress.json
  cat slider_fit_npmle_unimod_fast100_20261206/scheduler/failures.json
  squeue --user=wdenault
  sacct -u wdenault -S 2026-12-06 -X --format=JobID,JobName%45,State,ExitCode,Elapsed,Timelimit

Slurm logs are under slider_fit_npmle_unimod_fast100_20261206/logs/.
Job names start snuf100_. Keep scheduler/state.sqlite for resume.
Retries preserve successful tissues and allow up to three attempts per task.
Exhausted or ambiguous tasks are listed in failures.json. Explicit resume
resets exhausted retry counters; ambiguous submissions require inspecting
their unique Slurm job names before retrying. Other tasks keep progressing.
Resume adopts live jobs and refuses a duplicate live controller.
For analyses alone after all scans complete:
  bash job/submit_slider_npmle_unimod_fast100_20261206.sh analysis

Optional resource overrides before start/resume:
  export NS_MAX_JOBS=300        # 1..300; shared across both methods
  export NS_USER_JOB_LIMIT=1000 # 3..1000; counts all user jobs
  export NS_MEMORY_MIB=49152    # default 24576; larger-memory retries
  export NS_MAX_ATTEMPTS=3
  export SLURM_ACCOUNT=pi-dfreedman
Resource overrides apply when launching a controller; numerical settings are
fixed in this release and its run manifest. Do not edit live run code/settings.

INPUTS AND PRIORS
Settings: script/analysis_slider_npmle_unimod_fast100_20261206/scan/settings.R
Bootstrap source directory:
  summary_slider_em/frozen_cs_refit/run_20261204_093837_ZYpes8/
This is a directory, not a single RDS. Preparation reads results.rds and each
bootstrap/tissue_NNN/bootstrap_result.rds, then calculates the arithmetic mean
of its accepted 17-point weight vectors separately for each tissue/method.
It verifies the saved bootstrap summaries, complete status, nonnegative
normalized weights, all 27 tissues, and unimodality of every unimodal replicate.
There is no extra pseudocount, floor, p-value filter or uniform blend in this
scan. Zeros in the imported mean remain zero. The original training/bootstrap
used high-purity reported CSs and two zero pseudocounts; those settings are
already represented in the saved bootstrap weights. The mean of zero-mode
unimodal sequences remains zero-mode unimodal (the constraints are convex).

All 18,263 genes in the original cached expression manifest enter the scan,
including genes without a CS in the training run. Tissue/sample/genotype QC
matches the existing Smooth scan. QC-skipped tissues remain explicit records,
not fabricated fits. The original cached expression/covariates and renamed-gene
identities are reused. Full genotype/phenotype model fitting is required for
the new priors; frozen prior-training likelihood matrices cannot replace it.

Each new fit starts cold with L=10, estimates effect and residual variances,
and keeps the tissue slider prior fixed. Maximum 100 inner iterations,
tolerance 0.0001, min_abs_corr=0.5, min_obs=5. Numerically valid iteration-capped
fits are saved as iteration_cap with converged=FALSE and included in summaries,
as in the earlier analysis; they are never described as converged. Numerical
failures block overall completion. Inspect fit_audit.csv and the error logs.

The fitter/private library and cached preprocessing are taken from:
  results_slide_prior_smooth_em_2026-11-19/
  (model.rds, CACHE_ROOT, environment/library.path, and expression-cache inputs)
The old gene results are not used as warm starts and need not contain all genes.
The scan requires exactly 18,263 unique gene indices in that expression cache.
Preparation also checks the comparison directories and ggplot2, gridExtra and
matrixStats before starting workers. It loads the original module data.table
before private libraries, matching the earlier cached preprocessing.
SUSIE_ANALYSIS_R_LIBRARY defaults to $HOME/R/frozen_slider_001_R42.
SLIDER_R_LIBRARY optionally overrides the original private slider library.
No packages are installed or changed by the bundle.

FITS AND PRIOR WEIGHTS
  slider_fit_npmle_unimod_fast100_20261206/
    manifest.rds                     fixed input/code/environment manifest
    scheduler/progress.json          current phase and counts by task status
    scheduler/failures.json          exhausted or ambiguous task attempts
    scheduler/state.sqlite          durable submission ledger; keep for resume
    scheduler/tasks.csv             inventory at last controller startup
    prior_import_audit.csv            accepted bootstrap counts/source hashes
    fit_audit.csv                     every method/gene/tissue, convergence/QC
    missing_genes.csv                 unfinished method/gene indices
    SCAN_COMPLETE.rds                all 2 x 18263 gene results validated
    logs/                            Slurm logs and per-worker errors
    npmle/
      priors.csv                     tissue + w_01,...,w_17 actually used
      inputs/genes.csv               gene name/index/expression-ID mapping
      iteration_001/results/gene_000001.rds, ...
      receipts/                      validated completed-gene records
    unimodal/                        same structure

Example R reads:
  root <- "/project2/mstephens/wdenault/susie_mix"
  priors <- read.csv(file.path(root,"slider_fit_npmle_unimod_fast100_20261206/npmle/priors.csv"))
  gene <- readRDS(file.path(root,"slider_fit_npmle_unimod_fast100_20261206/npmle/iteration_001/results/gene_000001.rds"))
  names(gene$tissues)
  fit <- gene$tissues[["Adipose Tissue"]]$fit_slide_prior
  # fit$delta_prior, fit$pip, fit$sets, fit$alpha_delta, fit$V, fit$sigma2

SUMMARIES
  summary_slider_npmle_unimod_fast100_20261206/
    npmle/
      delta_summary.rds/.csv
      cross_tissue_summary.rds/.csv
      plot/                          distributions, cross-tissue posteriors,
                                     pair counts and correlation heatmaps
      vs_susie1.0/
        comparison_summary.rds/.csv
        agreement_summary.rds        includes zero-CS fitted regions
        selected_cases.csv, case_data/
        plot/                        PIPs, CS counts/sizes/overlaps, TSS,
                                     descriptive likelihood metrics,
                                     changed-lead and one-vs-two-CS cases
    unimodal/                        same analysis, independent outputs
    prior_sensitivity/
      npmle_vs_unimodal/
      npmle_vs_smooth001/
      npmle_vs_em025/
      unimodal_vs_smooth001/
      unimodal_vs_em025/
      smooth001_vs_em025/
      extracted/                     reusable compact per-gene summaries

The numbered 01--08 analysis scripts preserve the existing analysis_slider_em
summaries and comparisons in this independent folder. Source one in RCC RStudio
after setting Sys.setenv(NS_METHOD="unimodal") (default npmle). For scripts
03/05/07/08 also set Sys.setenv(NS_BASELINE="1"); for 01/02/04/06 use "0".
The submitted pipeline sets these automatically. No additive-p filter is used.
Each prior has a dedicated SuSiE 1.0 comparison against saved results/GENE.rds.
Expression case plots use the original GTEx data and saved source priors;
two-lead display regressions follow the existing comparison workflow.

Sensitivity comparisons read these exact historical runs:
  Smooth001: results_slide_prior_smooth_em_2026-11-19/iteration_001/results/
  EM025:     results_slide_prior_em/iteration_025/results/
They never substitute a later iteration. Incomplete historical scans are
compared on their available common gene/tissue/SNP identities; missing genes,
invalid fits and sample mismatches are listed in input_inventory.csv/audit.csv.
Comparison summaries retain maximum PIPs, CS counts, lead changes, CS overlaps,
PIP changes, the actual saved priors, variances, and descriptive saved ELBOs.
Primary plots require matching SNP sets and compatible sample metadata; exact
sample-ID matching remains distinguished from sample-count-only matching.

Posterior scatter colours (strict lfsr < 0.05):
  red: y only; blue: x only; green: both; light grey: neither.
  Missing lfsr is marked unavailable, never significant.
slider_posterior.* uses the equal mixture of a gene/tissue's reported CS
posteriors and computes its lfsr from that same mixture, including mass at zero.
slider_posterior_overlapping_cs.* shows all CS pairs sharing at least one SNP,
with each CS's own lfsr; pairs are not assumed to be one-to-one effect matches.
Cross-tissue posterior scatter plots use the same colour rule. Undefined
correlations remain missing; no correlations are imputed for clustering.
The comparisons with historical scans assess sensitivity across fitted runs;
different warm starts, numerical stopping and variance fits can also matter.
Saved ELBO differences are not exact marginal likelihood-ratio tests.

Analysis task mapping (NS_ANALYSIS_TASKS can select one before `analysis`):
  1 npmle summaries + SuSiE comparison; 2 unimodal summaries + SuSiE comparison;
  3 npmle/unimodal; 4 npmle/Smooth001; 5 npmle/EM025;
  6 unimodal/Smooth001; 7 unimodal/EM025; 8 Smooth001/EM025.
Example: NS_ANALYSIS_TASKS=3 bash job/submit_slider_npmle_unimod_fast100_20261206.sh analysis
All are resumable; inspect analysis_stage_errors.csv and per-stage audit/error
CSVs. Completion of a summary stage means its snapshot was handled, including
any explicitly audited unavailable cases. It is not a claim of zero audit rows.

The bundle contains code only. It has been tested locally using native small
fits and synthetic comparison data. It does not submit jobs until you run the
launcher. See VALIDATION.txt for the tested scope and limits.
