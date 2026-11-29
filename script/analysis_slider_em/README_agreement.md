# Agreement and case-plot update, 2026-11-29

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
| `agreement_cs_count_distribution.csv` | Number of comparable gene/tissue regions at each additive/slider CS-count combination, including 0 |
| `agreement_more_fewer_by_tissue.csv` | Counts, denominators and fractions with fewer/equal/more slider CSs, overall and by tissue |
| `agreement_cs.csv` | Each reported CS's size, coverage, purity, lead and exact SNP members |
| `agreement_overlap_pairs.csv` | Every additive/slider CS pair within a comparable region, including zero-overlap pairs |
| `agreement_matches.csv` | Selected one-to-one CS matches |
| `agreement_overlap_summary.csv` | Matched fraction for each model, exact-set and same-lead counts, and one-to-many overlaps |
| `agreement_complex_cases.csv` | Regions with additive >=3 vs slider 1, or additive 1 vs slider >=3 |
| `agreement_one_cs_changed_lead_tss.csv` | Exactly one CS each, different leads: signed/absolute TSS distances and missingness reasons |
| `agreement_tss_summary.csv` | Paired cohort size, median distances and fraction with slider closer to the TSS |
| `agreement_errors.csv` | Per-fit read/validation failures |

PNG names: `agreement_cs_counts.png`, `agreement_more_fewer_by_tissue.png`,
`agreement_cs_overlap.png` (when matches exist), and
`agreement_changed_lead_tss_density.png`.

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
Ambiguous/missing annotations or incompatible chromosomes give NA. Both density
curves use the same paired gene/tissue cohort and bandwidth; reflection at zero
corrects the boundary for absolute distances. No annotation file means counts
and overlaps still run, with unavailable TSS distances. Edit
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
