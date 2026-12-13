GTEx NPMLE and unimodal-at-zero scans: reuse completed fits, finish missing genes
Release: 2026-12-06 reuse100 frozen-prior fix; new fits use tol=0.0001 and max_iter=100.
300 fit jobs, 60-second rolling refill, then automatic summaries/comparisons.

INSTALL FIX AND RESUME ON RCC
The reported job 64635278 failed before creating a run manifest or fitting
genes. This fix replaces its code and resumes the same output/scheduler tree.
Upload slider_npmle_unimod_reuse100_frozen_priors_fix_rcc_2026-12-06.zip to your RCC home, then:

  cd /project2/mstephens/wdenault/susie_mix
  unzip -o ~/slider_npmle_unimod_reuse100_frozen_priors_fix_rcc_2026-12-06.zip -d .
  sha256sum -c script/analysis_slider_npmle_unimod_reuse100_20261206/SHA256SUMS.txt
  NS_MAX_JOBS=300 NS_USER_JOB_LIMIT=1000 NS_ANALYSIS_TASKS='1-8%2' bash job/submit_slider_npmle_unimod_reuse100_20261206.sh resume

The -o extraction option is needed to replace the faulty preparation code.
The archive contains code only; no manifests, scheduler databases or results.

This is a NEW run in separate code, job, results, summary, lock and scheduler
directories. The old slider_fit_npmle_unimod results and December 4 launchers
are preserved. Installation includes no results and does not cancel old jobs.
Preparation validates and imports completed genes independently per method.
Sources, in preference order:
  slider_fit_npmle_unimod/
  slider_fit_npmle_unimod_fast100_20261206/  (if the previous fast100 run exists)
At least one source manifest must exist. It checks matching priors, inputs,
gene/tissue identities, environment and model/QC settings, permitting only
tol/max_iter to differ. An incompatible source manifest stops preparation.
Each accepted result needs a valid completion receipt including its checksum,
complete tissue coverage and valid fits/QC records. Missing receipts, partial
genes or invalid gene files are audited and left for fitting, with fallback
to the other source when possible. Already completed iteration-capped fits
are retained with their original converged=FALSE flags.

Accepted result RDS files are copied byte-for-byte; original settings and
source run IDs inside them are retained. New run-owned receipts explicitly
record their source paths, checksums and numerical controls. The source trees
are never modified. The result collection intentionally has mixed numerical
settings: retained fits have their original settings; only missing/unfinished
gene-method pairs are fitted cold at tol=0.0001/max_iter=100.
Old partial gene files are not imported. Both methods remain independent:
for example, completed NPMLE is kept even if unimodal for that gene is missing.

Import happens before dispatch, is recoverable after interruption, and is
frozen by REUSE_COMPLETE.rds. Resume within this new run reuses completed
genes and its own checkpointed tissues. Later arrivals in the source runs
are not continuously imported after that initial preparation completes.
No existing results need to be deleted, moved or renamed.

ROLLING DISPATCH AND AUTOMATIC COMPARISONS
One job fits one gene under one method across its available tissues.
Both methods cover all 18,263 genes: 36,526 gene/method pairs in total.
Verified imported pairs are marked complete and receive no fit job.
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
24 GiB controller (to validate saved genes); 8 GiB check; 40 GiB analyses.
R/4.2.0 and gsl are loaded. The controller follows NS_MEMORY_MIB if increased.
All jobs limit BLAS/OpenMP threads to one. The bootstrap priors, L=10,
variance estimation, QC and cold-start policy are the same as December 4.
Auxiliary expression-plot regressions also use 100 iterations and tol=0.0001.
Iteration-capped finite fits remain explicitly converged=FALSE; numerical
failures block completion rather than silently passing as completed fits.

STATUS AND RESUME
  bash job/submit_slider_npmle_unimod_reuse100_20261206.sh status
  bash job/submit_slider_npmle_unimod_reuse100_20261206.sh resume
  bash job/submit_slider_npmle_unimod_reuse100_20261206.sh pause

Status reports this run's live Slurm jobs, saved completion-receipt counts
per method, import progress, and the last controller snapshot. Reading status does not change
that snapshot's timestamp. Receipt counts do not revalidate file contents;
the completion check does. A result RDS can be a partial gene checkpoint.
The progress file can be stale after the controller exits: check live_jobs,
squeue and sacct as well as the saved phase/counts.

  cat slider_fit_npmle_unimod_reuse100_20261206/scheduler/progress.json
  cat slider_fit_npmle_unimod_reuse100_20261206/scheduler/failures.json
  cat slider_fit_npmle_unimod_reuse100_20261206/reuse_progress.csv
  squeue --user=wdenault
  sacct -u wdenault -S 2026-12-06 -X --format=JobID,JobName%45,State,ExitCode,Elapsed,Timelimit

Slurm logs are under slider_fit_npmle_unimod_reuse100_20261206/logs/.
Job names start snur100_. Keep scheduler/state.sqlite for resume.
reuse_audit.csv records which source supplied each pair and reasons a source
was not usable. fit_audit.csv records actual tol/max_iter per tissue.
After completion, fit_provenance.csv in both results and summary roots records
one row per gene/method, with new/reused origin and actual numerical settings.
The summaries and comparisons include both retained and newly fitted results.
Retries preserve successful tissues and allow up to three attempts per task.
Exhausted or ambiguous tasks are listed in failures.json. Explicit resume
resets exhausted retry counters; ambiguous submissions require inspecting
their unique Slurm job names before retrying. Other tasks keep progressing.
Resume adopts live jobs and refuses a duplicate live controller.
For analyses alone after all scans complete:
  bash job/submit_slider_npmle_unimod_reuse100_20261206.sh analysis

Optional resource overrides before start/resume:
  export NS_MAX_JOBS=300        # 1..300; shared across both methods
  export NS_USER_JOB_LIMIT=1000 # 3..1000; counts all user jobs
  export NS_MEMORY_MIB=49152    # default 24576; larger-memory retries
  export NS_MAX_ATTEMPTS=3
  export SLURM_ACCOUNT=pi-dfreedman
Resource overrides apply when launching a controller; numerical settings are
fixed in this release and its run manifest. Do not edit live run code/settings.

INPUTS AND PRIORS
Settings: script/analysis_slider_npmle_unimod_reuse100_20261206/scan/settings.R
Historical bootstrap source directory:
  summary_slider_em/frozen_cs_refit/run_20261204_093837_ZYpes8/
Reuse preparation reads the exact frozen NPMLE/unimodal vectors from the
first available source scan's manifest.rds. It verifies the cached data,
model/QC settings, all 27 tissues, nonnegative normalized 17-point weights,
zero-mode unimodality, and agreement with that source's method/priors.csv.
It preserves the full-precision vectors and zeros without recalculation or
renormalization. The target manifest's prior_source and prior_import_audit.csv
identify the source run, manifest and CSV checksums. Historical bootstrap
hashes are retained as provenance; the raw bootstrap files are not read.
An incomplete completion flag or unavailable raw bootstrap no longer blocks
reuse. The required priors are already frozen in the fitted source scan.
There is no extra pseudocount, floor, p-value filter or uniform blend.
Fresh non-reuse test fixtures still require a complete raw bootstrap.

All 18,263 genes in the original cached expression manifest enter the scan,
including genes without a CS in the training run. Tissue/sample/genotype QC
matches the existing Smooth scan. QC-skipped tissues remain explicit records,
not fabricated fits. The original cached expression/covariates and renamed-gene
identities are reused. Missing gene/method pairs require full model fitting;
frozen prior-training likelihood matrices cannot replace it.

Each new fit starts cold with L=10, estimates effect and residual variances,
and keeps the tissue slider prior fixed. Maximum 100 inner iterations,
tolerance 0.0001, min_abs_corr=0.5, min_obs=5. Numerically valid iteration-capped
fits are saved as iteration_cap with converged=FALSE and included in summaries,
as in the earlier analysis; they are never described as converged. Numerical
failures block overall completion. Inspect fit_audit.csv and the error logs.

The fitter/private library and cached preprocessing are taken from:
  results_slide_prior_smooth_em_2026-11-19/
  (model.rds, CACHE_ROOT, environment/library.path, and expression-cache inputs)
Completed old NPMLE/unimodal results are imported; missing pairs start cold.
The scan requires exactly 18,263 unique gene indices in that expression cache.
Preparation also checks the comparison directories and ggplot2, gridExtra and
matrixStats before starting workers. It loads the original module data.table
before private libraries, matching the earlier cached preprocessing.
SUSIE_ANALYSIS_R_LIBRARY defaults to $HOME/R/frozen_slider_001_R42.
SLIDER_R_LIBRARY optionally overrides the original private slider library.
No packages are installed or changed by the bundle.

FITS AND PRIOR WEIGHTS
  slider_fit_npmle_unimod_reuse100_20261206/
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
  priors <- read.csv(file.path(root,"slider_fit_npmle_unimod_reuse100_20261206/npmle/priors.csv"))
  gene <- readRDS(file.path(root,"slider_fit_npmle_unimod_reuse100_20261206/npmle/iteration_001/results/gene_000001.rds"))
  names(gene$tissues)
  fit <- gene$tissues[["Adipose Tissue"]]$fit_slide_prior
  # fit$delta_prior, fit$pip, fit$sets, fit$alpha_delta, fit$V, fit$sigma2

SUMMARIES
  summary_slider_npmle_unimod_reuse100_20261206/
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
Example: NS_ANALYSIS_TASKS=3 bash job/submit_slider_npmle_unimod_reuse100_20261206.sh analysis
All are resumable; inspect analysis_stage_errors.csv and per-stage audit/error
CSVs. Completion of a summary stage means its snapshot was handled, including
any explicitly audited unavailable cases. It is not a claim of zero audit rows.

The bundle contains code only. It has been tested locally using native small
fits and synthetic comparison data. It does not submit jobs until you run the
launcher. See VALIDATION.txt for the tested scope and limits.
