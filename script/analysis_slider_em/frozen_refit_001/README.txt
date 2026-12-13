FROZEN SLIDER ITERATION-001 PRIOR REFITS -- RCC BUNDLE
Prepared 2026-12-02

IDENTITY-MAP FIX (v2)

The previous release could stop with "Ambiguous L1 gene identity map" before
reading any saved gene likelihoods. It rejected duplicates anywhere in the
optional expression-ID fallback map, even when exact gene/tissue matches were
available. This release keeps exact matches, collapses identical fallback
pairs, and refuses only genuinely ambiguous fallback assignments. Numeric
version stripping now preserves PAR_Y and other non-version suffixes.

Use the v2 archive: slider_frozen_refit_001_rcc_2026-12-02_v2.zip.
For the failed job 64379098, no analysis checkpoints were created: installing
this update and starting a new run is sufficient. Keep your existing R packages.
Before submitting, a small read-only check is available:

  module load R/4.2.0
  export SUSIE_ANALYSIS_R_LIBRARY="$HOME/R/frozen_slider_001_R42"
  export R_LIBS_USER="$SUSIE_ANALYSIS_R_LIBRARY"
  Rscript --vanilla script/analysis_slider_em/frozen_refit_001/check_inputs.R

It checks metadata/package availability and saved likelihood reconstruction
in the first eligible gene among at most five files. It does not fit priors or
write output files. A successful sample check does not validate every source
file; the submitted analysis checks all source files.

QUICK START

Upload slider_frozen_refit_001_rcc_2026-12-02_v2.zip to your RCC home directory.
Run these commands on RCC:

  cd /project2/mstephens/wdenault/susie_mix
  unzip -o ~/slider_frozen_refit_001_rcc_2026-12-02_v2.zip -d .
  bash job/submit_frozen_slider_001.sh

The ZIP installs the dedicated script/analysis_slider_em/frozen_refit_001/
folder and two new job scripts. It contains no fitted data. Unzipping again
replaces these bundle files; it does not replace original Slider results.
Each submission without an output argument creates a NEW analysis directory.

DEFAULT ANALYSIS

  Source: informed Slider iteration 001, all observed tissues.
  Fits: unrestricted NPMLE and asymmetric discrete unimodal-at-zero.
  Gene cohorts: all genes, p < 1e-2, p < 1e-4, p < 1e-6.
  Penalty: 2 * log(pi_zero) in BOTH fits, once per tissue fit.
  Resources: account pi-dfreedman; partition/qos caslake;
             1 CPU, 40 GB memory, 23 hours; module R/4.2.0.

There is no bootstrap and no new gene fitting. Saved gene/effect parameters,
including variances and other-effect residual contributions, remain fixed.
The penalty means the fit labelled NPMLE is a penalized simplex estimate;
it is not the unpenalized MLE. Its mode is not constrained. Only Unimodal0
enforces monotonicity toward zero on both sides, including the zero weight.

SETTINGS AND RSTUDIO

Edit script/analysis_slider_em/frozen_refit_001/settings.R before a new run.
The defaults above are already filled in. In RCC RStudio, open run.R in that
folder and click Source. The script locates its adjacent support files.
RStudio prints the output directory and displays comparison plots at the end.

To resume in RStudio, set output_dir to the previously printed absolute
directory and keep resume=TRUE, then Source run.R. Only one RStudio process
should write to that directory. The Slurm launcher also uses a file lock.

Direct CLI alternative (on an appropriate compute allocation):

  Rscript --vanilla script/analysis_slider_em/frozen_refit_001/run.R \
    /project2/mstephens/wdenault/susie_mix

An optional second argument is the absolute existing output directory.
Environment overrides: SUSIE_MIX_PROJECT_DIR, SUSIE_SLIDER_RESULTS_ROOT,
SUSIE_L1_RESULTS_ROOT. The latter two can be absolute or project-relative.
The submit helper creates its own output directory or takes one as an argument.

R PACKAGES

Required: mixsqp and ggplot2 (ggplot2 >= 3.4.0 for linewidth support).
Optional: data.table accelerates row binding. No SuSiE package or genotype
data are needed for the production frozen refit.

If required packages are missing under R/4.2.0, use an analysis library,
separate from libraries used for fitting the original models:

  module load R/4.2.0
  export SUSIE_ANALYSIS_R_LIBRARY="$HOME/R/frozen_slider_001_R42"
  mkdir -p "$SUSIE_ANALYSIS_R_LIBRARY"
  R_LIBS_USER="$SUSIE_ANALYSIS_R_LIBRARY" Rscript --vanilla -e \
    'install.packages(c("mixsqp", "ggplot2", "data.table"), repos="https://cloud.r-project.org")'
  bash job/submit_frozen_slider_001.sh

Keep SUSIE_ANALYSIS_R_LIBRARY exported when resubmitting. The launcher sets
R_LIBS_USER from it. RStudio must use the same library for identical resumption.
No package installation or update is performed by the analysis itself.

INPUTS

Default project:
  /project2/mstephens/wdenault/susie_mix

Saved Slider fit directory, relative to project:
  results_slide_prior_smooth_em_2026-11-19/iteration_001/results/
with gene_NNNNNN.rds and matching gene manifest:
  results_slide_prior_smooth_em_2026-11-19/inputs/genes.csv

The actual prior saved within EACH fit is used. A latest_priors.csv file is
not substituted. Different saved priors across genes/batches are allowed.
Needed fit fields: delta_grid, delta_prior, delta_prior_counts, alpha, V,
delta_forced, input_p. The full alpha_delta array is not required.

Additive p values are read from:
  experiments/slider_l1_initialization/run_susie_2026-11-19/
    reports/full/summary/gene_summary.csv

The L1 report is used ONLY for gene selection, not for likelihoods or variances.
Selection uses neg_log10_min_p_additive where available, with min_p_additive
as fallback. Comparison is strict: equality at a cutoff is excluded.
For example, p=1e-8 passes all three filters. The smallest additive SNP p per
gene is the selection statistic, not a gene-level multiplicity-adjusted p.
If status exists in the report, only status="ok" supplies a usable p value.
Missing p values remain in the all-genes fit but are excluded by the filters.

Join first by exact gene and tissue. Where both manifests have expression_id,
a stable ID (without numeric version suffix) supports an audited renamed-gene
fallback. Identical duplicate mapping pairs are collapsed. If the fallback
is many-to-many, or the source stable ID belongs to multiple source genes,
the fallback is disabled for that ID. Exact gene/tissue matches still take
precedence. Unresolved ambiguous matches have missing p values: they remain
in the all-genes cohort and are excluded from p-filtered cohorts. Inspect
fit_audit.csv's pvalue_match column for actual match outcomes. The optional
gene_identity_audit.csv reports candidate fallbacks, including ambiguities
that may not matter because the corresponding exact gene matches exist.
Sample-size mismatches are flagged in fit_audit.csv; they are not silently
treated as newly computed p values from the iteration-001 data.

Completed iteration-cap fits are included by default and flagged. Set
converged_only=TRUE to exclude them. No credible-set filter is applied.
QC-skipped/no-fit tissue entries are audited and omitted. V=0 components are
constant with respect to the slider prior and are omitted from optimization;
genes containing only such components remain in cohort gene counts.

LIKELIHOOD RECONSTRUCTION AND OPTIMIZATION

For tissue t, gene i, and active effect ell, let p_old[j] be the actual
strictly positive saved prior at grid point j. Let q_free[j] be
delta_prior_counts[ell,j], and q_fixed be the posterior SNP mass on the
forced-additive SNPs and any explicit null SNP. The recovered row is

  A[i,ell,j] = q_fixed + q_free[j] / p_old[j].

The additive term retains alternatives whose likelihood is independent of
the slider prior. The implementation checks A %*% p_old = 1 within tolerance.
Original zero-prior columns cannot be recovered; such inputs stop the run.

For selected genes S, both methods maximize

  sum_{i in S, ell: V[i,ell]>0} log(sum_j A[i,ell,j] * pi[j])
      + 2 * log(pi[zero]),

subject to pi >= 0 and sum(pi)=1. Thus larger numbers of active effects give
more likelihood rows; this is an effect-level objective, not an average
giving every gene exactly one unit of weight.

Unimodal0 additionally enforces

  pi[-1] <= ... <= pi[0] >= ... >= pi[1].

This is a DISCRETE prior on the 17 saved slider grid values, not a continuous
uniform-density model with a separately plotted atom. It is parameterized by
mixing the 81 discrete uniforms on contiguous grid intervals containing zero.
Nonnegative mixture weights guarantee the constraint; every such unimodal
grid probability vector can be represented. Left and right shapes may differ.
The mode can be tied across a plateau. Two pseudocounts alone do not impose
this shape on the unrestricted fit. mixsqp solutions require KKT gap < 1e-6.

HOW TO INTERPRET THE SCORES

The reconstruction corresponds to each effect's LAST SAVED COORDINATE UPDATE.
Later coordinate or variance updates can make these differ from likelihoods
recomputed with all final partial residuals. This distinction is particularly
relevant for iteration-cap fits. No fresh residuals are computed in this run.

For any candidate prior pi, data_loglik is sum log(A %*% pi). It is a frozen
conditional log-likelihood RATIO score relative to the saved evidence in each
row. The actual source prior in each row has data score zero by construction.
Unknown row constants cancel when comparing candidates on identical rows.
This is NOT the absolute full multi-effect marginal likelihood or SuSiE ELBO.

Every fitted candidate is evaluated on the SAME unfiltered recovered rows
within its tissue, including candidates fitted after p-value filtering.
It is also evaluated on every filtered cohort. This separates the filter
used for estimation from the filter used for evaluation.

Use likelihood_scores_all_genes.csv for the main per-tissue comparisons:
  estimate_filter: genes used to estimate pi.
  method: NPMLE or Unimodal0.
  evaluation_filter: all_genes here.
  n_genes: eligible fitted genes, including those with only V=0 components.
  n_genes_with_active_components, n_components: contributing observations.
  data_loglik: unpenalized sum of frozen log ratios; larger is better.
  mean_loglik: data_loglik divided by the number of active components.
  zero_penalty: 2 * log(pi_zero), applied once per tissue.
  penalized_loglik: data_loglik + zero_penalty.
  source_prior_data_score: 0, the reference for unpenalized scores.

likelihood_scores.csv also contains the cross-evaluations on each filter.
Do not compare sums evaluated on different cohorts as if they used the same
observations. overall_likelihood_scores.csv sums all-gene scores across
tissues; check n_tissues, n_components and comparable_all_tissues. TRUE means
the candidate has a fit for every observed tissue. FALSE means some observed
tissues lack fits, so inspect tissue_status.csv and coverage before comparing.

All-gene unrestricted NPMLE maximizes its own penalized all-gene training
score, so its advantage on that score is expected. These are in-sample
comparisons, not held-out validation or proof of better true-prior recovery.
Additive-p selection also changes the fitted population and can favor
additive signals; the all-gene evaluation does not remove that selection.

OUTPUTS AND PLOTS

The submit helper prints a unique output directory below
  summary_slider_em/frozen_refit_001/run_*

Within it:
  refitted_priors.csv                  both estimated 17-point priors
  likelihood_scores_all_genes.csv     common-cohort scores per tissue
  overall_likelihood_scores.csv       scores summed across tissues
  likelihood_scores.csv               all cross-evaluation combinations
  cohorts.csv                         retained gene/component counts
  refit.rds                           fits, priors, scores and metadata
  likelihoods/tissue_NNN.rds          compact recovered rows and source priors
  likelihood_index.csv                tissue-to-RDS map
  fit_audit.csv, component_audit.csv   source fits, joins and component use
  gene_identity_audit.csv             optional fallback map and ambiguities
  tissue_status.csv, errors.csv       omissions and validation failures
  snapshot_coverage.csv               source files available vs expected
  manifest.rds, sessionInfo.txt       settings and provenance
  progress.rds, COMPLETE.txt          analysis progress/completion

For each of all_genes, p_lt_1e-02, p_lt_1e-04, p_lt_1e-06:
  plots/<filter>/both_methods.png
  plots/<filter>/NPMLE.png
  plots/<filter>/Unimodal0.png
  plots/<filter>/both_methods_plot.rds

All tissues appear as facets, with independent y scales. There are no
bootstrap counts or confidence intervals. Dots denote probabilities below
plot_zero_tol (default 1e-3), displayed at zero; triangles denote the rest.
The actual saved probabilities and likelihood calculations are unchanged.
Use plot_zero_tol=1e-6 before a new run if you prefer that display threshold.

Also produced:
  plots/all_genes_data_loglik.png
  plots/all_genes_penalized_loglik.png

RESUME AFTER AN INTERRUPTION

Use the EXACT printed output directory, with unchanged analysis settings:

  bash job/submit_frozen_slider_001.sh \
    /project2/mstephens/wdenault/susie_mix/summary_slider_em/frozen_refit_001/run_YOUR_DIRECTORY

The submission receipt and slurm_JOBID.out/.err logs live in that directory.
Extraction checkpoints are atomically saved after EVERY gene; fits after
each tissue/filter/method. Reused genes are not re-read from their large
original RDS files. Progress summaries print every 100 genes. Plots and final
summary files are regenerated at completion; source fits are never replaced.

Resuming verifies the settings, source snapshot sizes/mtimes, metadata hashes,
analysis-code hashes and mixsqp/ggplot2 versions. If these changed, use a NEW
output directory. Do not upgrade packages or reinstall changed analysis code
in the middle of a run you intend to resume. Unexpected/corrupt inputs stop
fitting with an errors.csv diagnostic rather than silently dropping them.

The source file list is frozen at the start. Files arriving later are ignored
until a new analysis is started. COMPLETE.txt means this snapshot finished;
it does not assert that the upstream iteration had completed every gene.

VALIDATION AND LIMITS

See VALIDATION.txt for completed local tests. This bundle has not been run on
the actual RCC files or submitted to RCC from this workstation. It validates
the required saved fields and joins at runtime. The resource request is a
starting allocation, not a measured full-dataset memory/time requirement.

To run the portable fixture test from the project root:
  Rscript --vanilla script/analysis_slider_em/frozen_refit_001/tests/test_pipeline.R

This creates synthetic data and outputs under tmp/, with no original data use.
