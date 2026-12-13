CACHED FROZEN-PRIOR RESTART -- prepared 2026-12-03

This bundle resumes the ANALYSIS from the compact extraction already completed
by RCC job 64398560. It installs a separate script folder and separate job files.
It does not change the original extraction code, source gene fits, old analysis
directory, or the paused EM controller. No original gene-fit RDS is opened.

QUICK START ON RCC

Upload slider_frozen_refit_cached_rcc_2026-12-03.zip to your home directory:

  cd /project2/mstephens/wdenault/susie_mix
  unzip -o ~/slider_frozen_refit_cached_rcc_2026-12-03.zip -d .
  bash job/submit_frozen_slider_cached.sh

Defaults: pi-dfreedman; caslake partition/QOS; 1 CPU, 40 GB, 23 hours; R/4.2.0.
The launcher uses ~/R/frozen_slider_001_R42, where you installed the packages.
Override this with SUSIE_ANALYSIS_R_LIBRARY if needed. No packages are installed
or updated by this bundle. Required packages: mixsqp and ggplot2 >= 3.4.0;
optional data.table speeds up binding. The script does not contact RCC remotely.

DEFAULT INPUT

  /project2/mstephens/wdenault/susie_mix/summary_slider_em/frozen_refit_001/
    run_20261202_193218_CJwUPz/

The new script reads manifest.rds and ALL checkpoints/genes/gene_NNNNNN.rds
inside this directory. These are compact likelihood extractions, not the large
original gene fits. It requires the full set indexed by the old manifest and
verifies checkpoint identities. Missing/corrupt checkpoints stop the run; there
is deliberately no fallback to raw gene fits or silent partial-tissue analysis.

The old likelihoods/tissue_001.rds alone is insufficient for the default mode.
Only one tissue matrix existed because the previous code began fitting the first
tissue before aggregating the remaining tissues. The compact gene checkpoints
contain the extracted tissue information needed to assemble the rest.

All tissue matrices are assembled and saved BEFORE any optimization. Thus a
subsequent optimizer failure cannot block the other matrices. Reading compact
checkpoints still takes I/O time, but the large raw-fit extraction is not repeated.
Once assembly.rds exists, resuming reuses those matrices without reading the
compact gene checkpoints again (it only checks their file metadata).

The snapshot contains 18,050 source gene files, not a guarantee that upstream
iteration 001 was complete. The old snapshot_coverage.csv is copied if available.
No newly arriving raw gene fits are added during this cached analysis.

ANALYSIS AND COMPONENT SELECTION

Both unrestricted NPMLE and asymmetric discrete unimodal-at-zero are fitted for:
all genes; minimum additive p < 1e-2; p < 1e-4; p < 1e-6. Both use exactly
2*log(pi_zero), once per tissue fit. Pseudocounts make NPMLE a penalized estimate.
The saved p values and gene identities are reused; no p values are recomputed.
Equality at a cutoff is excluded. Missing p values are kept only in all_genes.

ALL saved components with estimated effect variance V > 0 are used, regardless
of whether they have a reported credible set. V=0 components are omitted. The
uploaded Adipose matrix has 17,984 eligible genes x 10 positive-variance slots =
179,840 rows. These are not 179,840 credible sets.

This matches the component-selection rule in the successful fixed-prior
simulations: all V>0 components, not sets$cs_index. In the 50%-null experiment,
all four fitted slots stayed positive: 18,000 x 4 = 72,000 unfiltered rows, and
9,083 x 4 = 36,332 at p<1e-4. Null referred to absence of true causal QTLs, not
absence of fitted CSs. CS-only refitting would be a separate sensitivity analysis;
the compact checkpoint schema does not retain the reported CS membership.

The unimodal prior is a discrete probability vector on the 17 slider points,
with pi[-1] <= ... <= pi[0] >= ... >= pi[1]. It is parameterized by mixtures of
the 81 discrete uniforms on contiguous intervals containing zero. Asymmetry
and tied plateaus are allowed. There is no continuous density/zero-atom scaling
comparison in this model. NPMLE is not constrained to have its mode at zero.

WHAT THE OPTIMIZER CHANGES

mixsqp is run on the unperturbed likelihood (eps=0), with explicit accurate
settings and column generation for the unimodal basis. eps=1e-12 is a fallback.
Every candidate must pass a separate KKT check on the original, unperturbed
objective. If needed, independent pairwise mass transfers with exact scalar
line searches attempt recovery. Acceptance remains KKT gap < 1e-6. No tolerance
is relaxed just to accept a fit. Each fit saves its native solver attempts,
true KKT gap, recovery count, and a bound on the remaining objective gap.

The original RCC NPMLE failure was NOT exactly reproduced locally: the old
NPMLE routine passed on Windows. A separate full-basis unimodal test did report
native convergence while failing the exact KKT check. This repair handles
such numerical stopping discrepancies without assuming a proven RCC root cause.

Successful fits are saved immediately; tables and plots are updated after each
tissue. A failed fit is recorded and the others continue. If any requested fit
fails, the run ends with a nonzero exit and no COMPLETE.txt. Resume retries only
missing fits, preserving accepted ones. See fit_errors.csv and failed_attempts/.

OUTPUT AND RESUME

Each fresh submission creates and prints:
  summary_slider_em/frozen_refit_cached/run_YYYYMMDD_HHMMSS_XXXXXX/

  likelihoods/tissue_NNN.rds     ALL assembled compact tissue likelihoods
  likelihood_index.csv          tissue -> matrix filename, gene/row counts
  assembly.rds                  assembly completion marker and matrix hashes
  fits/tissue_NNN_*.rds          accepted fits, priors and numerical diagnostics
  refitted_priors.csv            both 17-point priors by tissue and gene filter
  cohorts.csv                   selected genes and contributing component counts
  optimizer_diagnostics.csv     solver, true KKT gap, timings, objective-gap bound
  likelihood_scores.csv         all estimation/evaluation filter combinations
  likelihood_scores_all_genes.csv  every candidate on identical all-gene rows
  overall_likelihood_scores.csv  all-gene scores summed across tissues
  refit.rds                     current fits, tables, metadata, complete flag
  progress.rds, fit_errors.csv, COMPLETE.txt
  fit_audit.csv, component_audit.csv, assembly_status.csv (checkpoint input mode)

For each gene filter (all_genes, p_lt_1e-02, p_lt_1e-04, p_lt_1e-06):
  plots/<filter>/both_methods.png
  plots/<filter>/NPMLE.png
  plots/<filter>/Unimodal0.png
  plots/<filter>/both_methods_plot.rds

Plots have no bootstrap counts or CIs. Dots mark probabilities below 1e-3,
displayed at zero; triangles mark larger values. This only changes display,
not saved estimates or scores. Edit plot_zero_tol before a new run if desired.
Score plots omit non-finite values; the CSV retains them, including -Inf.

Resume using the NEW printed directory, not the old failed extraction directory:

  bash job/submit_frozen_slider_cached.sh /absolute/NEW/output/directory

Settings, optimizer code, package versions and cached inputs must be unchanged.
An abrupt process kill can leave an empty .writer directory. After confirming
the old process/job has stopped, remove ONLY that empty lock before resubmitting:

  rmdir /absolute/NEW/output/directory/.writer

An ordinary handled error removes the lock automatically. The Slurm launcher
also holds a process lock. Do not start RStudio and Slurm on the same output.
On an interrupted assembly, compact checkpoints may need to be read again;
the original raw-fit extraction is still never repeated.

RSTUDIO AND LOCAL PARTIAL VALIDATION

Edit settings.R, then open run.R and click Source. Its defaults target RCC.
To validate explicitly with only pre-aggregated matrices, use:
  input_mode="tissue_matrices"
  cache_dir="/absolute/path/to/copied/old/run"
This mode processes ONLY existing likelihoods/tissue_NNN.rds and records its
partial scope. Do not select it for the 27-tissue RCC recovery when the old
directory contains only tissue_001.rds. Keep input_mode="gene_checkpoints" there.

INTERPRETING LIKELIHOOD SCORES

For each active component, the previous extraction recovered
  A[j] = fixed_posterior_mass + free_posterior_count[j] / actual_saved_prior[j].
Each source row satisfies A %*% saved_prior = 1. The fitted objective is
  sum_selected_rows log(A %*% pi) + 2*log(pi_zero).
Rows refer to each component's last saved coordinate update. They are not
necessarily the likelihoods at freshly recomputed final partial residuals.

Every candidate is evaluated on the same unfiltered recovered rows in its tissue
and also on every p-filtered cohort. These are frozen conditional log-likelihood
RATIO scores relative to the saved row evidence, not the full multi-effect
marginal likelihood or SuSiE ELBO. Data and pseudocount penalties are reported
separately. The original saved-prior data score is zero by construction.
Do not compare sums on different evaluation cohorts as if they had the same data.
Check comparable_all_tissues before comparing totals; partial totals can have
different tissue coverage. This flag refers to the available assembled input
scope, not to completion of the upstream source run.

All-gene NPMLE maximizes its own penalized training objective. That expected
advantage is not held-out evidence of better prior recovery. P-value filtering
changes the selected population. Numerous weak components may have almost-flat
likelihoods, but this does not establish that their aggregate effect is harmless.

Validation details are in VALIDATION.txt. No RCC job was submitted from this
workstation. No CS-only result or 27-tissue real-data result is claimed locally.
