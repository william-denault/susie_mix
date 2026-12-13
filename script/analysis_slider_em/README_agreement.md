# Agreement and case-plot update, 2026-11-29

## Default purity-filtered counts and likelihood histogram, 2026-11-30

Upload `output/slider_agreement_cs_sizes_rcc_2026-11-30.zip` to your RCC home directory,
then unzip it into the project and rerun 08 in RStudio:

```bash
unzip -o ~/slider_agreement_cs_sizes_rcc_2026-11-30.zip \
  -d /project2/mstephens/wdenault/susie_mix
```

```r
setwd("/project2/mstephens/wdenault/susie_mix")
source("script/analysis_slider_em/08_explore_agreement.R")
```

This bundle updates only agreement exploration/plotting and documentation/tests.
07 can keep running; no resummarization or refitting is needed. It does replace
08, so reapply any custom `keep_tissues` or `converged_only` choices at its top.

Two overlaid-line plots show proportions of lead SNPs in shared signed-distance
bins. Negative is upstream and positive downstream, accounting for gene strand.
At the top of 08, edit `tss_bin_width_kb <- 25`,
`tss_xlim_kb <- c(-500, 500)` and `tss_purity_threshold <- 0.5`.
The central 25 kb bin spans [-12.5, 12.5) kb. These are binned proportions,
not kernel density estimates. Narrowing the viewing range does not drop leads
from denominators. The legend gives the denominator for each curve.

- `plot/agreement_changed_lead_tss_proportion.png`: exactly one reported CS
  in each model, different leads, and valid distances for both. The two curves
  use the same paired gene/tissue cohort as before. No additional purity filter
  is applied to this existing cohort.
- `plot/agreement_all_cs_tss_proportion.png`: every reported CS with finite
  purity **strictly greater than** `tss_purity_threshold`, for both models,
  in comparable gene/tissue regions. This includes multi-CS regions and regions
  where only one model reports CSs. Each CS contributes its lead once, including
  repeated leads across different CSs/tissues. Each model is normalized by its
  own number of eligible leads with valid TSS distances; no pairing of CSs is
  required. Tissue/convergence choices apply to both plots.

The all-CS plot uses annotations frozen in the agreement checkpoint manifest.
For a standalone exported summary without checkpoints, it falls back to the
annotation configuration recorded by 07 and checks it against the saved TSS
and strand. Missing/ambiguous annotation, chromosome mismatch or changed TSS
is excluded and recorded in `agreement_all_cs_tss_leads.csv`.
`agreement_all_cs_tss_summary.csv` audits purity exclusions and TSS availability
by model; `agreement_changed_lead_tss_bins.csv` and
`agreement_all_cs_tss_bins.csv` contain the plotted counts and proportions.
All CSV/RDS data stay outside `plot/`. The old
`agreement_changed_lead_tss_density.png`, if present, is an earlier figure and
is no longer rewritten.

The default `plot/agreement_cs_counts.png` now gives the CS-count table as
a heatmap after applying **purity strictly > `tss_purity_threshold` to both
models**. It includes all comparable gene/tissue regions after tissue and
convergence selection, including zero-CS fits and regions whose CSs all fail
the purity filter. Missing purity does not pass, and is counted in the audit.
Unlike the TSS curves, this count table does **not** require a TSS annotation.
Each cell counts gene/tissue regions; the subtitle gives the total CS counts
and `100 * (slider - additive) / additive`. That percentage is NA when additive
has zero qualifying CSs. The cell colours use a square-root scale and cell
labels give the actual counts.
The old unfiltered default image is overwritten on rerunning 08; its replacement
has the title `CS counts with purity > 0.5`. The previous filtered filename
`plot/agreement_high_purity_cs_counts.png` is retained as an identical figure.
`agreement_cs_count_distribution.csv` and the new `agreement_cs_count_table.csv`
also use filtered counts, as do the more/equal/fewer-by-tissue figure and CSV.

New CSVs, all outside `plot/`:

- `agreement_high_purity_counts_by_gene_tissue.csv`: raw and filtered counts,
  their difference, more/equal/fewer status and purity exclusions per region.
- `agreement_high_purity_cs_count_distribution.csv`: one row per count-table
  cell, with additive count, slider count and number of gene/tissue regions.
- `agreement_high_purity_cs_count_table.csv`: the same table in matrix form;
  rows are slider CS counts and columns are additive CS counts.
- `agreement_high_purity_cs_count_summary.csv`: totals and percentage difference,
  more/equal/fewer region counts and purity exclusions, overall and by tissue.

Set `plot_reported_cs_counts <- TRUE` in 08 only to additionally draw the
unfiltered counts as `plot/agreement_reported_cs_counts.png`. The default is
FALSE. Raw counts remain in `agreement_reported_cs_count_distribution.csv` and
the existing per-region availability audit `agreement_counts_by_gene_tissue.csv`.
The cutoff does not change existing overlap matches or the paired changed-lead
TSS cohort. All figures in one 08 run use the same partial/complete snapshot.

### Likelihood-difference histogram

`plot/agreement_likelihood_both_high_purity_cs.png` shows
`2(log lik slider - log lik SuSiE 1.0)` for comparable gene/tissue regions in
which **both** models have at least one CS passing the same strict purity
cutoff. This defines a qualifying/non-dummy CS for this plot. Forced delta = 0
does not disqualify a high-purity CS. TSS annotation and delta lfsr are not used.
The selected tissue and `converged_only` settings apply as usual.

The values are the saved `likelihood_difference` from 07, which uses final
ELBO plus the sum of KL terms for each full model. This is expected log
likelihood under the fitted variational posterior, not a maximized likelihood
ratio with a calibrated chi-square test. Positive values favour slider under
this descriptive measure. Purity selects the cohort; no model is refitted or
pruned when computing this metric. Negative and zero differences are retained.
Missing/non-finite metrics and pairs without supported sample matching are
excluded explicitly. Sample matching can be by IDs or, when IDs are absent,
by equal sample counts, as recorded by 07.

At the top of 08, `likelihood_hist_bins <- 50L` controls the histogram, and
`likelihood_hist_xlim <- NULL` can be changed to e.g. `c(-50, 100)` to zoom.
Zooming does not remove values from the histogram calculation, summaries or CSVs.
The outputs beside the summary RDS are:

- `agreement_likelihood_audit.csv`: every comparable region, qualifying CS
  counts, saved metric, convergence/sample flags and inclusion/exclusion reason.
- `agreement_likelihood_values.csv`: the gene/tissue pairs actually plotted.
- `agreement_likelihood_summary.csv`: eligible/excluded totals, positive/zero/
  negative counts, fraction positive, mean, median and range.
- `agreement_likelihood_histogram_bins.csv`: bin bounds and counts.

No new 07 summary is needed: existing summaries already store CS purity and
the metric. Empty partial cohorts produce an explanatory placeholder figure.

### CS-size quantiles

08 also writes `agreement_cs_size_quantiles.csv`, with one row per model overall
and per tissue, after the same strict purity cutoff. CS size is the number of
SNP members in the saved CS (`n_snps`), with one observation per CS. The cohort
contains comparable gene/tissue regions after the tissue/convergence settings;
it includes regions where only one model has a qualifying CS. TSS annotation,
delta lfsr and forced-delta flags are not used. These are marginal size
distributions, not a paired comparison restricted to matched CSs.

Edit `cs_size_probs <- c(0, .25, .5, .75, .9, .95, 1)` at the top of 08.
Columns `q0`, `q25`, `q50`, `q75`, `q90`, `q95`, `q100` are minimum, quartiles,
upper quantiles and maximum. R's type-7 quantiles are used, so interpolated
quantiles can be fractional even though CS sizes are integers. `n_cs` is the
number with valid sizes; excluded/missing sizes are counted separately.
`agreement_cs_size_values.csv` contains the underlying qualifying CS rows.

In RStudio after 08:

```r
agreement$cs_size_quantiles[agreement$cs_size_quantiles$tissue == "All tissues", ]
```

## Why step 03 says 8,052 genes

Step 03 plans one task for every gene having at least one reported slider CS
in the saved delta summary. The denominator is fixed by that input, not by
the progress of step 03. `Partial: 1223/8052` means 1,223 gene tasks have been
processed; each can contain many tissues and zero, one or multiple selected
plot cases. The final fraction will be 8052/8052 if the input cohort is unchanged.
Always inspect `comparison_errors.csv` too: processed genes can have per-fit errors.

Only saved cases are available to 05 while 03 runs. Rerun 05 after more genes
finish to pick up the additional cases. The older job's uncheckpointed rows
could not be recovered, although reusable individual case files were preserved.
The current checkpointed job reuses its finished gene tasks on restart.

At 1,223 genes in 1:07:19, the average is about 18 genes/minute, corresponding
to roughly 6.3 more hours for the remaining genes **if that rate persists**.
This is a rough projection: file sizes, selected cases and disk load vary.

## Install without overwriting your plot choices

Upload `slider_agreement_and_plots_rcc_2026-11-29.zip` to your RCC home directory,
then run in the RCC terminal:

```bash
unzip -o ~/slider_agreement_and_plots_rcc_2026-11-29.zip \
  -d /project2/mstephens/wdenault/susie_mix
```

The bundle updates plot helpers, adds agreement scripts and extends the shared
checkpoint helper with an independent agreement stage. It preserves the existing
identities for stages 01–03. It does not overwrite settings.R, 04, 05 or 06, so
your current case lfsr threshold and exploratory filters remain in place.
There is no need to restart the running 03 or rerun 01/02 for this update.

In RStudio, rerun 05 to redraw the cases currently available:

```r
setwd("/project2/mstephens/wdenault/susie_mix")
source("script/analysis_slider_em/05_plot_cases.R")
```

The editable `case_lfsr_threshold` at the top of your existing 05 still controls
the slider dot colouring. Centres are larger (2.1 versus 1.5), with larger CS
rings, common PIP limits, a plain background, compact colourbar, bold panel
titles and the original three blue genotype box colours. SuSiE 1.0 has no
slider subtitle or colourbar. Conditional-expression panels share their y range.

## Likelihood annotation

The header now reports `2(log lik slider - log lik additive)` using the same
descriptive metric as the older EM plots: final saved ELBO plus the sum of
component KL terms. Positive values favour slider under that metric. This is
not a calibrated likelihood-ratio test or p-value. Missing or non-finite ELBO/KL,
sample mismatch, or unavailable case provenance produce an explicit unavailable
annotation instead of a guessed value. Convergence is recorded in the agreement
tables; the default includes iteration-capped fits, as in the other summaries.

The values come from the original full-locus fits, not the two-lead regression
used in the bottom panels. Additive fits are read from
`results/<GENE>.rds`, `[[tissue]]$susie_add`. Slider fits are read from the selected
iteration under `results_slide_prior_smooth_em_2026-11-19`, via the gene-index
mapping. Source paths can be changed through the existing settings.

Old case caches did not store ELBO/KL. The first updated plot of each gene
therefore reads the original model files once and creates a small reusable
`summary_slider_em/iteration_001/model_comparison/genes/<GENE>.rds`.
Step 07 shares that cache and verifies file size/time signatures before reuse.
Expect extra disk reading on the first run. The figure note states when the
baseline has no saved sample IDs and only sample counts can be checked.
Case signatures must agree with the original fits used for the metric.

Only `one_cs_delta` and `additive_1_cs_vs_slider_2_cs` are case-plot subfolders.
All RDS outputs remain outside `plot/`; legacy plot RDS files are migrated into
the sibling `plot_data/` folder by the existing cleanup helper.

## Run the additional agreement analysis

07 works from all included gene files in 01, including fitted zero-CS regions.
It does not require step 03. This is a broader population than the 8,052-gene
case-selection population; genes with no included slider file in 01 are outside
its scope. It can run from a partial 01 and labels the result accordingly.
Rerunning after 01 grows adds the new genes while retaining valid checkpoints.

The new Slurm script runs 07 followed by 08 with the pi-dfreedman account,
caslake partition/QOS, 40 GB and 23 hours. To avoid competing with the current
job for disk I/O, submit it with:

```bash
sbatch --dependency=afterany:64216025 \
  /project2/mstephens/wdenault/susie_mix/job/summarize_slider_agreement_001
```

If that old job ID is no longer accepted by Slurm, submit the same script
without the `--dependency` option. `afterany` is intentional: completed 01 is
sufficient, even if 03 reaches its time limit. This new job may also take hours
because the original slider RDS files contain large posterior arrays. It saves
each completed gene under `checkpoints/agreement/genes/`; resubmit the same job
to resume. See `checkpoints/agreement/progress.rds` for the latest progress.

To draw/update agreement figures from a partial or complete 07 in RStudio:

```r
setwd("/project2/mstephens/wdenault/susie_mix")
source("script/analysis_slider_em/08_explore_agreement.R")
```

At the top of 08, set `keep_tissues <- c("Brain", "Nerve")` to restrict tissues,
or `converged_only <- TRUE` to restrict comparisons to two converged fits.
The raw 07 outputs retain all regions. No forced-delta or delta-lfsr filter is
applied to CS counts/overlaps: these answer a different question from dot colour.

## Tables and figures

Outputs below are in `summary_slider_em/iteration_001/`. Figures are PNGs
directly in its `plot/` directory and are labelled partial/complete. 08 overwrites
its aggregate exports using the selected tissues and convergence filter.

| Output | Meaning |
|---|---|
| `agreement_summary.csv` / `.rds` | Raw per-gene/tissue counts, availability, convergence, overlap statistics, shared-QC SNP count, PIP correlation and likelihood metric |
| `agreement_counts_by_gene_tissue.csv` | Availability/count audit for tissues selected in 08; convergence filtering affects downstream aggregates, not this audit |
| `agreement_cs_count_distribution.csv` / `agreement_cs_count_table.csv` | Purity-filtered CS-count contingency table, including 0, in long and matrix form |
| `agreement_reported_cs_count_distribution.csv` | Original reported-CS count combinations, without the additional purity cutoff |
| `agreement_high_purity_counts_by_gene_tissue.csv` | Per-region counts after the strict purity cutoff, including zero-CS regions and missing-purity audit |
| `agreement_high_purity_cs_count_distribution.csv` / `agreement_high_purity_cs_count_table.csv` | Purity-filtered contingency table in long and matrix form |
| `agreement_high_purity_cs_count_summary.csv` | Filtered CS totals, percentage difference and more/equal/fewer regions, overall and by tissue |
| `agreement_more_fewer_by_tissue.csv` | Counts, denominators and fractions with fewer/equal/more slider CSs after purity filtering, overall and by tissue |
| `agreement_cs.csv` | Each reported CS's size, coverage, purity, lead and exact SNP members |
| `agreement_overlap_pairs.csv` | Every additive/slider CS pair within a comparable region, including zero-overlap pairs |
| `agreement_matches.csv` | Selected one-to-one CS matches |
| `agreement_overlap_summary.csv` | Matched fraction for each model, exact-set and same-lead counts, and one-to-many overlaps |
| `agreement_complex_cases.csv` | Regions with additive >=3 vs slider 1, or additive 1 vs slider >=3 |
| `agreement_one_cs_changed_lead_tss.csv` | Exactly one CS each, different leads: signed/absolute TSS distances and missingness reasons |
| `agreement_tss_summary.csv` | Paired cohort size, median distances and fraction with slider closer to the TSS |
| `agreement_changed_lead_tss_bins.csv` | Signed-distance bins, counts and proportions for the paired changed-lead cohort |
| `agreement_all_cs_tss_leads.csv` | One row per reported CS in the comparable cohort, with purity/TSS eligibility and distances |
| `agreement_all_cs_tss_summary.csv` | Per-model purity exclusions, missing TSS counts and final lead denominators |
| `agreement_all_cs_tss_bins.csv` | Signed-distance bins, counts and proportions for all CSs passing the strict purity cutoff |
| `agreement_likelihood_audit.csv` / `agreement_likelihood_values.csv` | Likelihood cohort with inclusion reasons, and the subset actually plotted |
| `agreement_likelihood_summary.csv` / `agreement_likelihood_histogram_bins.csv` | Descriptive likelihood-difference statistics and histogram bins |
| `agreement_errors.csv` | Per-fit read/validation failures |

PNG names: `agreement_cs_counts.png`, `agreement_high_purity_cs_counts.png`, `agreement_more_fewer_by_tissue.png`,
`agreement_cs_overlap.png` (when matches exist), and
`agreement_changed_lead_tss_proportion.png`, `agreement_all_cs_tss_proportion.png`,
and `agreement_likelihood_both_high_purity_cs.png`.

A valid fit with no reported CS is counted as 0. Missing/QC-skipped/invalid fits
have NA counts, with explicit statuses. Known sample mismatches are excluded
from the comparable denominator. Missing sample IDs/counts are flagged; CS-set
comparisons can still be descriptive, but the likelihood metric requires at
least matching sample counts. Convergence filtering is optional in 08.

Overlap is exact biological SNP-ID intersection, with Jaccard = intersection /
union, overlap coefficient = intersection / smaller-set size, lead containment
and lead distance. Matches maximize the number of overlapping CS pairs first,
then total Jaccard, with each CS used at most once. The complete overlap graph
also records one CS intersecting several CSs in the other model. These are
potential splitting/merging patterns, not proof of independent biological signals.

For TSS, the default is the same GRCh38 gene GTF as the expression pipeline:
`/project2/mstephens/gtex/Homo_sapiens.GRCh38.103.chr.reformatted.collapse_only.gene.gtf.gz`.
Stable Ensembl IDs from the gene manifest take precedence over gene names when
available. TSS is start on + and end on -; signed distance is positive downstream.
Ambiguous/missing annotations or incompatible chromosomes give NA. Both models
use the same signed-distance bins; the changed-lead curves use a paired cohort,
while the all-CS curves have model-specific denominators. No annotation file
means counts and overlaps still run, with unavailable TSS distances. Edit
`agreement_annotation_file` in 07 to use another GTF or a compatible annotation CSV.

Useful next comparisons are CS-size/purity changes among matched pairs, unmatched
signals stratified by convergence and shared-QC coverage, and LD between different
leads. The first two have supporting columns in these outputs. Lead LD needs
the appropriate tissue genotypes: non-overlapping sets can still tag the same
signal, and different leads alone are a weak definition of disagreement.

## Validation

```bash
Rscript --vanilla script/analysis_slider_em/tests/test_slider_analysis.R
Rscript --vanilla script/analysis_slider_em/tests/test_agreement.R
```

The agreement tests cover zero-CS denominators, missing fits, sample mismatch,
interrupted/resumed summaries, plotting partial output, matching against exhaustive
enumeration, signed TSS distances, stable-ID annotation, cache provenance and
missing likelihood metrics. The existing suite checks the real two-lead slider
regression and complete four-panel plotting path with synthetic input transport.
Production RCC fits/GTEx data are not available in this local test environment.
