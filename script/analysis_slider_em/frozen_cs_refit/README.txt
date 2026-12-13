FROZEN HIGH-PURITY CS REFITS AND BOOTSTRAPS -- RCC -- 2026-12-03

QUICK START

Upload slider_frozen_high_purity_cs_rcc_2026-12-03.zip to your RCC home directory:

  cd /project2/mstephens/wdenault/susie_mix
  unzip -o ~/slider_frozen_high_purity_cs_rcc_2026-12-03.zip -d .
  bash job/submit_frozen_slider_cs.sh

Default: prepare selected likelihoods, refit BOTH methods in ALL tissues, then
100 paired gene-bootstrap replicates per tissue. No p-value filtering.
Account pi-dfreedman; partition/QOS caslake; 1 CPU, 16 GB, 23 hours; R/4.2.0.
The job uses ~/R/frozen_slider_001_R42 unless SUSIE_ANALYSIS_R_LIBRARY overrides it.
It needs your existing mixsqp and ggplot2 >= 3.4.0 packages; no installation is
performed by the job. data.table is optional for faster row binding.

This is a separate workflow: it installs script/analysis_slider_em/frozen_cs_refit/
and two new job files. Old refit/bootstrap scripts, raw fits, cached likelihoods
and their outputs are unchanged. Each new submission creates a new directory.

EXACT SELECTION RULE

Retain only effects that have a REPORTED, NONEMPTY credible set in the saved
Slider fit (component identities from sets$cs_index), a cached positive effect
variance V>0, and CS min.abs.corr STRICTLY > 0.5. The cutoff is purity_min in
settings.R. Unreported effect slots never qualify, even if their V is positive.
Empty sets, missing purity and purity exactly equal to the threshold are excluded.

"Non-dummy" here means a reported nonempty CS, not merely an allocated SuSiE
effect slot. Additive signals and slider value zero are retained. Existing CS
coverage selection is inherited from the saved fit; no new PIP, additive-p,
forced-additive-SNP, or convergence filter is introduced.

Both methods use EXACTLY the same selected rows. NPMLE optimizes unrestricted
17-point weights. Unimodal0 imposes nondecreasing weights up to zero and
nonincreasing weights afterwards, allowing asymmetry and plateaus. Both use
2*log(pi_zero), once per fit. This is a penalized NPMLE, not an unpenalized MLE.
The exact KKT tolerance remains 1e-6 with independent numerical recovery.

CS LABELS AND PROVENANCE

The bundle includes metadata/cs_labels_iteration001.rds: a compact copy of the
CS labels and source-file audit from your existing iteration-001 delta summary.
It contains 31,391 reported CSs and metadata for 18,050 source gene files across
27 tissues. It contains no raw gene fits, genotype/expression data or re-extracted
likelihoods. The default settings use this bundled snapshot, so a later change
to the live RCC delta_summary.rds will not silently change the CS selection.

Before selection, the script checks the CS summary against the frozen cache's
source manifest: exact source paths/basenames, file sizes and modification times.
All 18,050 matched in local validation. The old summary stored timestamps as
local text; source_mtime_tz="America/Chicago" reproduces those RCC timestamps.
These are recorded snapshot checks, not a fresh read/stat/hash of raw gene fits.

CS rows are then joined by gene, tissue AND component index, with gene/source-file
identity checks. Ambiguous or missing selected-component matches stop preparation;
they are not silently substituted or dropped. A CS label from another model fit
must never be joined solely because the gene name matches.

DEFAULT CACHED INPUT

  /project2/mstephens/wdenault/susie_mix/summary_slider_em/frozen_refit_001/
    run_20261202_193218_CJwUPz/

This is the completed extraction from the earlier failed optimizer job 64398560.
In input_mode="auto", a complete tissue-matrix index is preferred. Otherwise
the workflow reads the compact checkpoints/genes/gene_NNNNNN.rds files for genes
with qualifying CSs. These are NOT the large original iteration-001 gene-fit RDSs.
It never calls the original likelihood extractor or reads genotype/expression.

The old run has only the first aggregated tissue matrix, but its compact gene
checkpoints supply the other tissues. No raw likelihood extraction is repeated.
If you have a newer complete matrix cache, set cache_dir to that output before
starting a new run; the same snapshot checks still apply. Environment override:
SUSIE_FROZEN_CACHE_DIR. An incomplete matrix-only copy cannot silently stand in
for all 27 tissues: missing requested tissues cause an error.

All selected tissue matrices are written BEFORE any fitting. Once selection.rds
exists, resuming uses those matrices and does not reread compact gene checkpoints.
Preparation interrupted before that marker may reread compact checkpoints, but
still never opens the original gene-fit files.

LIKELIHOOD MEANING

Selecting a CS selects its corresponding EFFECT ROW. The cached likelihood row
still integrates over all SNP alternatives from that effect's saved coordinate
update; it is not a likelihood restricted to SNPs inside the credible set.

The selected M is identical to the corresponding rows of the cached matrix:
  M[j] = fixed_posterior_mass + free_posterior_count[j] / actual_saved_prior[j].
M contains likelihood ratios (not logarithms), with 17 columns in the saved grid
order. No smoothing, rescaling or new variance fitting is done during selection.
The zero pseudocount rows are added by the optimizer, not stored in M.

Scores are sum(log(M %*% pi)), plus the separately reported 2*log(pi_zero) penalty.
They are frozen last-coordinate conditional likelihood ratios, NOT the absolute
full multi-effect marginal likelihood or SuSiE ELBO. Both methods are evaluated
on identical selected rows within tissue. The source-prior data score is zero
by the original row normalization. No held-out performance claim is made.

BOOTSTRAP

Within each tissue, resample genes WITH at least one selected CS, with replacement,
using the same number of contributing genes as observed. Keep all selected CS
rows from each sampled gene together, with that gene's sampled multiplicity.
The same draw is used for both methods. Do not independently resample CS rows.
Two zero pseudocounts stay fixed in every fit and are never resampled.

CS membership/purity selection, likelihoods and variances remain fixed throughout.
The 95% pointwise percentile intervals are conditional on those saved quantities
and the selected-CS population; they do not include uncertainty from rediscovering
CSs or re-estimating variances. Tail intervals use tail sums within each replicate.
With 100 replicates, percentile endpoints are approximate; these are not
simultaneous confidence bands over the entire slider prior.

All original tissue refits finish before bootstrapping starts. Tissues are then
bootstrapped sequentially. Within each tissue, summaries and plots update every
10 replicates; each individual method fit is checkpointed immediately. Failed fits
are recorded and other fits/tissues continue. Resume retries the SAME failed draw.
The root-level combined bootstrap summary/mean plot updates after each tissue.

OUTPUT LOCATIONS -- FITTED WEIGHTS AND MATRICES

The submit helper prints a unique TOP-LEVEL directory:
  summary_slider_em/frozen_cs_refit/run_YYYYMMDD_HHMMSS_XXXXXX/

Inside that directory:
  likelihoods/high_purity_cs/tissue_NNN.rds
      Selected M, grid, row_metadata (gene/tissue/component/CS/purity), contributing
      genes and original source priors. This is the reusable selected likelihood.
  likelihood_index.csv              maps tissue names to matrix paths and IDs
  cs_counts_by_tissue.csv            cached genes, contributing genes and CS counts
  selected_components.csv           selected effect/CS metadata across tissues
  source_snapshot_check.csv         the filename/size/timestamp/path checks
  selection.rds, PREPARE_COMPLETE.txt

  refitted_priors.csv               fitted weights: tissue, method, delta, probability
  fits/tissue_NNN_NPMLE.rds          original NPMLE fitted object; weights in $prior
  fits/tissue_NNN_Unimodal0.rds      original unimodal fitted object; weights in $prior
  refit.rds                        all original fits ($fits) and weights ($priors)
  likelihood_scores.csv             selected-row data and penalized scores
  refit_errors.csv, REFIT_COMPLETE.txt

  bootstrap/tissue_NNN/bootstrap_result.rds
      Per-tissue original fits, replicate weight matrices ($weights), pointwise
      summary ($summary), zero/tail summary ($metrics), accepted counts and metadata.
  bootstrap/tissue_NNN/checkpoints/bootstrap_NNNNNN.rds
      Actual sampled gene indices and both fitted objects for that replicate.
  bootstrap/tissue_NNN/plots/bootstrap_means_with_ci.png
  bootstrap/tissue_NNN/plots/bootstrap_means.png         no CI/bootstrap count
  bootstrap/tissue_NNN/progress/after_000010/           saved periodic snapshots

  bootstrap_summary.csv             combined means/SDs/pointwise intervals
  bootstrap_tail_summary.csv        combined zero/tail probabilities and intervals
  bootstrap_success.csv, bootstrap_errors.csv
  plots/refitted_priors.png         both original priors across available tissues
  plots/bootstrap_means.png         both bootstrap mean priors across completed tissues
  results.rds, progress.rds, COMPLETE.txt

Missing/failed bootstrap fits are NA in weight matrices and excluded from numerical
summaries; accepted/attempted counts are always reported. Inspect failures before
interpreting an incomplete bootstrap. COMPLETE.txt requires every requested fit
and bootstrap replicate to pass for all tissues with qualifying CSs. Tissues with
no qualifying CSs appear in cs_counts_by_tissue.csv and have no fitted prior.

Plots use dots for probabilities below plot_zero_tol (default 1e-3), displayed at
zero, and triangles otherwise. Numerical weights/intervals remain unchanged.

RESUMING AND OPTIONAL STAGES

Resume with the exact TOP-LEVEL output directory printed by the submit helper:

  bash job/submit_frozen_slider_cs.sh /absolute/path/to/frozen_cs_refit/run_YOUR_RUN

Do not pass a per-tissue bootstrap directory. Keep data, engine, R/package versions
and statistical settings unchanged. To change n_boot or purity_min, start a new
output directory. show_plots, update_every and stage may change on resume.

For just the selected matrices and original refits first:

  SUSIE_FROZEN_CS_STAGE=refit bash job/submit_frozen_slider_cs.sh

Then run the normal resume command above to add the bootstrap in that SAME directory.
Stage=prepare only writes selected matrices. Stage=bootstrap checks/reuses original
fits before bootstrapping; stage=all is the default. The stages are in settings.R
or can be set with SUSIE_FROZEN_CS_STAGE before submission.

After a normal interruption/error, writer locks are removed. A hard kill/timeout
can leave empty .writer directories at the root and inside a tissue bootstrap.
Only AFTER confirming that the previous job/process has stopped, clear those
empty locks within that run and resume (replace the path first):

  cs_out="/absolute/path/to/frozen_cs_refit/run_YOUR_RUN"
  find "$cs_out" -type d -name .writer -empty -exec rmdir {} \;
  bash job/submit_frozen_slider_cs.sh "$cs_out"

There is no automatic scheduler resubmission loop. A single Slurm job holds flock;
do not run RStudio and Slurm against the same output simultaneously.

RSTUDIO / READ-ONLY CHECK

In RCC RStudio, edit this folder's settings.R and Source run.R. Defaults already
point to the RCC project, source cache and bundled CS labels. RStudio must have
the same packages/library as the Slurm job for compatible resume.

Optional metadata preflight on RCC (no fitting/raw-gene reads):
  module load R/4.2.0
  export R_LIBS_USER="$HOME/R/frozen_slider_001_R42"
  Rscript --vanilla script/analysis_slider_em/frozen_cs_refit/check_inputs.R

VALIDATION

See VALIDATION.txt. Locally, the actual Adipose selection is 1,950 rows x 17,
from 1,714 genes, rather than 179,840 positive-variance slots. Both refits and
two paired bootstrap draws passed. The other 26 real matrices and their 100-draw
bootstraps have not been run locally; they will run on RCC from the saved cache.
