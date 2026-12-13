LOCAL ALL-GENE FROZEN-PRIOR BOOTSTRAP -- 2026-12-03

Open script/analysis_slider_em/RUN_bootstrap_frozen_all_genes_local.R in RStudio
and click Source. The Windows project and input paths are already filled in.
It uses the supporting scripts already in this project. Required R packages:
mixsqp and ggplot2 >= 3.4.0. The script prints an installation command if needed.

INPUT AND DEFAULTS

  Input: temp_frozen_prior/likelihoods/tissue_001.rds (Adipose Tissue).
  All 17,984 eligible saved genes; 179,840 positive-variance effect rows.
  100 bootstrap replicates for BOTH NPMLE and asymmetric unimodal-at-zero.
  Exactly two zero pseudocounts per fit, including each original fit.
  95% pointwise percentile intervals; seed 20261203.
  Save summaries and update plots every 10 replicates, plus final results.
  Individual method fits are checkpointed immediately, even between updates.

This script is ONLY the all-gene analysis. It applies no additive-p or CS filter.
Gene fits, variances, partial residual likelihoods, and their extraction remain
fixed. It does not rerun SuSiE, EM, the four-filter analysis, or any RCC job.

BOOTSTRAP DEFINITION

Within the tissue, sample G gene IDs with replacement from its G eligible genes.
Keep ALL saved effect rows of every sampled gene together, repeated as often as
that gene was sampled. Do not resample the individual effect rows independently.
Genes with no active component rows remain eligible resampling units.
Both methods fit the SAME sampled genes in a given replicate, making the
comparison paired. The two zero pseudocounts are added after resampling and are
never resampled. The original all-gene estimates are fitted once as references.

Each replicate maximizes the same frozen conditional objective as the original
analysis, with gene multiplicities from that bootstrap sample. Unimodal0
enforces monotonic probability weights toward zero using the existing discrete
uniform-mixture parameterization. Native solver stopping is independently
checked; the KKT tolerance is unchanged at 1e-6.

Each prior weight's interval is its empirical 2.5% and 97.5% bootstrap quantile
(R quantile type=7). These are pointwise percentile intervals, not simultaneous
bands. They describe variation under gene resampling CONDITIONAL on the saved
likelihoods and variances; variance-estimation and gene-refitting uncertainty
are not included. With 100 draws, tail quantiles are approximate. At least two
accepted replicates are required to report intervals; before that they are NA.
Tail-probability intervals are computed from the tail sum in each replicate,
not by adding individual weight confidence limits.

OUTPUTS

Every fresh run creates and prints a new directory under:
  summary_slider_em/bootstrap_frozen_all_genes_local/run_*/

  original_fits.rds             original NPMLE and Unimodal0 fitted objects
  checkpoints/bootstrap_NNNNNN.rds  draw indices, random stream, both fitted objects
  bootstrap_result.rds          current complete summary/weights/result object
  bootstrap_summary.csv         original weights, bootstrap means/SDs and pointwise CIs
  bootstrap_tail_summary.csv    zero/tail probabilities and their intervals
  bootstrap_diagnostics.csv     success/failure, exact KKT gap, elapsed times and errors
  bootstrap_success.csv         attempted/accepted/failed counts by method
  progress.rds, manifest.rds, sessionInfo.txt, COMPLETE.txt

  plots/bootstrap_means_with_ci.png  separate method panels, original fit in grey,
                                    running mean in blue, percentile interval band
  plots/bootstrap_means.png          both running means together, no CI or bootstrap count
  plots/original_fits.png            both original estimates, no CI or bootstrap count
  plots/bootstrap_means_with_ci_plot.rds

The progress/after_000010/, after_000020/, etc. subdirectories preserve the
summaries and plots at those checkpoints. Top-level summaries show the latest
state. Every probability/interval is saved on its original numerical scale.
Only plots display values below plot_zero_tol (default 1e-3) at zero with dots;
other points use triangles. Confidence limits use the same display rule.

RStudio returns an object named frozen_bootstrap_result:

  frozen_bootstrap_result$output_dir
  frozen_bootstrap_result$original$NPMLE$prior
  frozen_bootstrap_result$original$Unimodal0$prior
  frozen_bootstrap_result$weights$NPMLE       # n_boot x 17 matrix
  frozen_bootstrap_result$weights$Unimodal0
  frozen_bootstrap_result$summary            # means, SDs, CIs, accepted counts
  frozen_bootstrap_result$metrics            # zero and tail summaries
  frozen_bootstrap_result$counts

Failed/missing replicates have NA rows in the weight matrices. Summaries use
accepted fits for each method and explicitly report those counts. If failures
occur, the summaries reflect the accepted subset; inspect the diagnostics and
retry failures before treating the requested bootstrap as complete.

RESUME

Replace output_dir <- NULL in the RUN block with the exact printed directory,
keep the statistical settings unchanged, and click Source again. Random streams
and sampled gene IDs are saved. Completed fits are reused; missing/failed fits
are retried on the SAME draws. A failure never silently creates a replacement
draw. Interrupting one method does not lose the other method's completed fit.

Changing n_boot, seed, pseudocounts, confidence level, plotting tolerance, input
data, engine code, R version or package versions requires a new directory.
show_plots and update_every may change on resume. retry_failed defaults to TRUE.
The script preserves the R session's RNG state when constructing bootstrap draws.

After a normal interruption/error, the writer lock is removed automatically.
After a hard RStudio/PC shutdown, an empty .writer directory may remain. Only
after confirming no process is still using this output, remove that empty
directory before resuming. Completed files remain on disk.

COMPLETE.txt is written only after all requested replicates pass for both
methods. The R object also has complete=TRUE/FALSE. Ordinary fit failures are
recorded and the remaining replicates continue. No existing source data or
previous analysis outputs are replaced by a fresh run.
