GTEx scans using bootstrap mean NPMLE and unimodal-at-zero slider priors
Release: 2026-12-04 v2 (individual gene/method jobs)

RUN ON RCC
  cd /project2/mstephens/wdenault/susie_mix
  unzip -o ~/slider_npmle_unimod_full_scan_rcc_2026-12-04_v2.zip -d .
  bash job/submit_slider_npmle_unimod.sh

The launcher submits a persistent Slurm controller. After preparing and
validating the inputs, it submits ONE job for ONE gene under ONE method,
covering that gene's available tissues. There are 18,263 x 2 = 36,526 tasks.
The same generic job script receives the method and gene index as arguments;
there is no need to generate 36,526 separate script files.

Every 120 seconds the controller checks which jobs have finished, then submits
new tasks to fill available slots. Default: at most 80 pending/running fit
jobs, including jobs temporarily absent from accounting. It never waits for
the rest of a batch to finish. The last gene, 18263, is included for both
methods. There are no EM iterations or synchronized prior updates.

Account: pi-dfreedman; partition/QOS: caslake. Fit jobs: one CPU, 24 GiB, 23h.
Controller/preparation/check: 8 GiB; analyses: 40 GiB. R/4.2.0 and gsl are loaded.
Each method has its own genotype extraction and checkpoints. Completed tissues
are reused on retry. An individual long tissue fit can still hit wall time;
the split prevents one job from accumulating hundreds of genes' runtime.
Existing Smooth/EM/SuSiE files remain read-only.

After all pairs finish, a separate completion check validates the final
receipts. Only then are the eight automatic summary/comparison tasks launched,
at most two at a time. The controller continues monitoring their completion.
It hands off to a successor before 21 hours, with an afterany dependency on
itself; already submitted fit jobs continue independently. You can disconnect
from MobaXterm after submission. No desktop session needs to stay open.

Status:
  bash job/submit_slider_npmle_unimod.sh status
Resume after failure or timeout:
  bash job/submit_slider_npmle_unimod.sh resume
Resume outstanding/failed analyses after the scans are complete:
  bash job/submit_slider_npmle_unimod.sh analysis
Pause new submissions (already submitted jobs may finish):
  bash job/submit_slider_npmle_unimod.sh pause
Wait for the controller to exit at its next poll, then use resume to continue.

Do not delete outputs to resume. Compatible completed gene/tissue fits are
reused; failed or interrupted tissue fits are retried, up to three attempts
per task. Other tasks continue when one fails. If retries are exhausted, the
controller records needs_attention; correct the cause and use resume. Explicit
resume resets exhausted retry counters; automatic controller handoffs do not.
Resume also adopts any still-running jobs, and does not launch a second live
controller. Submission intents are saved before sbatch; ambiguous responses
are reconciled by unique job names, never blindly resubmitted. An unresolved
job is marked ambiguous in scheduler/failures.json and requires checking its
job name in squeue/sacct. Preserve state.sqlite; deleting it risks duplicates.
The launcher does not resume, stop or modify any older EM controller.

UPGRADING THE PREVIOUS BUNDLE
Let its old worker array finish or stop its old jobs before installing v2;
do not change live workers' code. The new launcher refuses to overlap recorded
active v1 jobs. It can cancel only that workflow's recorded pending downstream
dependency jobs. A manifest matching the original v1 release is migrated only
when every prior, input and model setting is unchanged. The run ID and fitted
results are preserved; scheduler/migration/manifest_v1.rds retains the backup.
Completed pairs are discovered from the existing RDS receipts, so they are
not rerun just because the new CSV scheduler receipt is absent.

Optional resource overrides, set before submission:
  export NS_MAX_JOBS=40            # default 80; 1..250 fit jobs in flight
  export NS_MEMORY_MIB=49152        # default 24576; 49152 for memory retries
  export NS_MAX_ATTEMPTS=3          # default 3 attempts before manual attention
  export NS_USER_JOB_LIMIT=300      # total user queue cap; reserve controller slot
  export SLURM_ACCOUNT=pi-dfreedman
Job limit/memory can change on resume when no controller is live. NS_WORKERS is
accepted as a legacy alias for NS_MAX_JOBS. Queue polling is fixed at 120 seconds.
All prior/data/model settings and
the bundled analysis code are frozen by the run manifest. Restore the original
files if a changed-code warning appears; do not mix settings in one output.
Slurm and shell locks are released by the operating system when jobs exit.

INPUTS AND PRIORS
Settings: script/analysis_slider_npmle_unimod/scan/settings.R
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
and keeps the tissue slider prior fixed. Default maximum 1000 inner iterations,
tolerance 1e-5, min_abs_corr=0.5, min_obs=5. Numerically valid iteration-capped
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
  slider_fit_npmle_unimod/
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
  priors <- read.csv(file.path(root,"slider_fit_npmle_unimod/npmle/priors.csv"))
  gene <- readRDS(file.path(root,"slider_fit_npmle_unimod/npmle/iteration_001/results/gene_000001.rds"))
  names(gene$tissues)
  fit <- gene$tissues[["Adipose Tissue"]]$fit_slide_prior
  # fit$delta_prior, fit$pip, fit$sets, fit$alpha_delta, fit$V, fit$sigma2

SUMMARIES
  summary_slider_npmle_unimod/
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
Example: NS_ANALYSIS_TASKS=3 bash job/submit_slider_npmle_unimod.sh analysis
All are resumable; inspect analysis_stage_errors.csv and per-stage audit/error
CSVs. Completion of a summary stage means its snapshot was handled, including
any explicitly audited unavailable cases. It is not a claim of zero audit rows.

The bundle contains code only. It has been tested locally using native small
fits and synthetic comparison data. It does not submit jobs until you run the
launcher. See VALIDATION.txt for the tested scope and limits.
