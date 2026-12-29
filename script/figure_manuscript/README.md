# GTEx manuscript figures

Start in the `susie_mix` root. The scripts read the archived analyses. They use
base R graphics and Cairo for embedded fonts. Install data.table for the
four-model follow-up.

```sh
Rscript --vanilla script/figure_manuscript/build_all.R
```

Figure 2 and S35–S41 are collected in `output/figure_manuscript/figures`.
The source tables and standalone panels remain in the sibling directories.
To refresh the eight PDFs in a manuscript checkout, append the path to that
checkout as the only argument to build_all.R. This replaces the corresponding
files in its figures/gtex directory and leaves the LaTeX unchanged.

## Four-model follow-up and the six remaining figures

Run the following separately for S42–S47. Choose a fresh identifier for each
run. This reads the local inputs and requires no new fits.

```sh
Rscript --vanilla --encoding=UTF-8 script/figure_manuscript/23_gtex_followup.R review_02
```

The figure folder is `output/figure_manuscript/figures/gtex_figures_review_02/`.
Use the six files named in its `figures.csv` in the paper's `figures/gtex/`.
The corresponding `summary/analysis/gtex_figures_review_02/` contains
source hashes, session information and the distance, expression and sharing
tables. The run used for verification was `audit_65958480_01`.

The follow-up uses the original GTEx exports, the recovered four-method
tables under `enrichment/comparison/mix18_followup/e1997c7d83caa2c6e82a0fcef191cbf6/20261225T224609_2437963`
and the aggregate CSVs in `summary/analysis/mix18_65958480_v3/`.
The 398,256 paired regions and the 490,509 fitted regions per Slider prior
answer different questions. The latter give the full expression curves
and shared-SNP results. S45 also restricts the data to the paired sample
and uses unique leads for recurrence of CS-level calls. S44, S46 and S47
use SNP-first MIX at iteration 18. Each comparison states the subset
assessed. The three-trait screen reports signal comparisons, which can
include the same gene in different tissues.

## Quick redraw of Figure 2d and S37

From the project root or the extracted panel bundle run

```sh
Rscript --vanilla script/figure_manuscript/02_agreement.R --panel
```

This needs only the script and the small file
`script/figure_manuscript/data/agreement_panel_rates.csv`.
Edit `plot_agreement_enrichment()` for style. The two panel files are
`agreement_2d.pdf` and `agreement_enrichment.pdf` under
`output/figure_manuscript/agreement/`, with PNG previews.
Running 02 without arguments rebuilds the counts and figures using the
scan summaries. The compact CSV is an archived copy. To update the snapshot
after a full build, copy `output/figure_manuscript/agreement/agreement_panel_rates.csv`
into the script's data directory.

## Editing the figure

| Script | Contents |
| --- | --- |
| 01_priors.R | Figure 2a and S35. Edit prior_examples, prior_palette and prior_cut. B and C use strict one-sided tails at 0.30. D ranks both estimates by the NPMLE two-sided tail mass, lists donor counts beside each tissue and marks 5% with a dashed guide. The code checks the MD5 against the weights recorded by the scan. |
| 02_agreement.R | Figure 2c,d and S36–S37. Counts include double zeros. Matching is rerun after filtering both models at purity > 0.5. |
| 03_expression.R | Figure 2e and S38. Change the unit or cutoff in plot_expression_panel. The main plot uses one observation per CS, 20 bins and the 0.05 threshold. |
| 04_sharing.R | Figure 2f,g and S39. Figure 2g uses every NPMLE gene–lead pair called in ≥10 tissues, selected before checking signs. Edit sharing_pairs to select the main and supplementary scatterplots. S39c uses all pairs with at least two estimable lead tissues per prior as the denominator. |
| 05_enrichment_sensitivity.R | TSS block bootstrap and exclusion analyses for the CS comparisons. |
| 06_gtex_figure.R | Figure 2 layout, titles, dimensions, schematic in panel b and SuSiE-MIX step-18 coding weights. |
| 07_gene_and_lead_checks.R | Gene-level agreement, changed leads stratified by CS lfsr, block intervals and the highlighted-point check. |
| 08_lead_direction.R | Original S40. Heterozygote midpoint and sign agreement for unimodal leads. |
| 08_s40_npmle.R | Current S40. Estimated β versus posterior mean δ, with tissue-specific sign agreement from the same lead records. See [RCC instructions](README_s40.md). |
| 08_s40_checks.R | Checks the recurring lead counts against S39, then stratifies sign agreement by genotype group size and zero counts. |
| 09_direction_stress.R | Figure S41. Deviation at the causal SNP under additive count means, call yield and sign agreement. See [the simulation instructions](../sim/README_direction_stress.md) for the pilot. Call save_stress_inputs() and save_stress_example() after a new pilot. The latter replays the phenotype draws and checks the archived deviations without refitting. |
| 14_likelihood_cases.R | Separate case review. Run script/analysis/slider_likelihood_extremes.R first, then 14 to create the index. The optional R package qpdf appends available regional plots. |
| 15_small_delta.R | Small-delta simulations with GTEx LD. Draws the pooled analysis and the four causal counts using the saved RCC fits. |
| 15_small_delta_history.R | Compares power and coverage at absolute delta 0.50 with the prior partial dominance and recessivity simulations. |
| 16_small_delta_by_pve.R | Four PVE rows with power, paired power gain and detection of non-additivity, pooling causal counts within PVE. |
| 19_delta_distribution.R | S42. Histograms exclude CSs with all mass fixed at zero and retain partially estimable CSs. Expression rates use the full scan under zero-count filters. |
| 20_mix18_followup.R | S44, S46 and S47. SNP-collapsed MIX, functional annotations and the exploratory GWAS comparison. |
| 21_lead_sharing.R | S45. Cross-tissue correlations, recurring CS calls at a unique lead and DNase overlap. |
| 22_lead_distance.R | S43. Lead-to-TSS distance, within-match lead changes and proximity of additional leads to matched signals. |
| 23_gtex_followup.R | Rebuild S42–S47 in a fresh directory. |
| export_gtex_scores.R | Small RCC export for complete 0.10 classifications in the full scan. |

## Small departures from additivity

After syncing the full simulation summary, run the following from the project root.
These standalone scripts leave the original report and simulation files unchanged.

```sh
Rscript --vanilla script/figure_manuscript/15_small_delta.R
Rscript --vanilla script/figure_manuscript/15_small_delta_history.R
Rscript --vanilla script/figure_manuscript/16_small_delta_by_pve.R
```

The first script requires only `output/slider_small_delta/previous_full/summary/replicates.rds`
and the existing R helpers in `script/simulation_slider_small_delta` or `small_delta_rcc`.
It checks the pooled results against `pooled.csv` and `delta_detection.csv` when available.
It writes to `output/figure_manuscript/small_delta`. To use other paths, pass the input
RDS and output directory as the first two arguments. Edit the colors and symbols at the
top of the script. The page and grid functions control the layout.

* `small_delta_overview.pdf` uses common axes across all five columns.
* `small_delta_by_k.pdf` enlarges the same panels on five pages, with the pooled
  analysis first. The vertical scales for power, coverage and gain adapt to each page.
* `performance_by_k.csv` contains the paired estimates and pointwise 95% Monte Carlo
  intervals. Filter to `purity_gt == 0.5` for the figures. The `All` values for K or
  scenario identify pooled rows. Each row combines all four PVE settings.
* `detection_by_k.csv` counts a true SNP as detected when Slider recovers it and the
  selected containing CS meets the specified delta lfsr threshold. The denominator is
  all true SNPs. `uncalled_pct_of_gains` uses only SNPs recovered by Slider alone in
  its comparison with additive SuSiE. `uncalled_gain_minus_all_loss_pp` subtracts
  every loss from those uncalled gains and divides by all true SNPs, in percentage
  points. This describes the observed recoveries and does not estimate a causal
  contribution of particular signals.

K is the true causal count. The fitted component limit was L = 10. All figures use
scenarios with a common absolute delta within each data set. Mixed magnitudes
remain in the original RCC tables. Pooling sums the counts before dividing by true
SNPs for power and by reported credible sets for coverage. Intervals retain all
conditions and both complementary sign replicates in each simulation block.

The optional second script requires the archived
`plot/sim_plot/summary_cache/replicate_metrics.rds`. It writes
`earlier_partial_effects.csv` using the current frequencies of K, PVE and the number
of positive deltas to standardize the historical estimates. This comparison is
descriptive. The draws and purity checks differ, and the Slider prior changed.

The third script uses the same input and output paths as the first. It creates
`small_delta_by_pve.pdf`, `power_by_pve.csv` and `detection_by_pve.csv`. Each row
pools K = 1 through 4 at a single PVE, counting one observation per true causal
SNP. In this run there are 4,000 causal SNP instances per PVE and magnitude.
Column a has a separate power scale in each row. Columns b and c use common
scales across rows. Column b shows paired gains over additive SuSiE in
percentage points. Its single y-axis range spans the lowest and highest paired
interval endpoints across all four PVEs, rounded outwards to ticks every
5 percentage points (edit `gain_step` to change). Both a and b have
capped 95% Monte Carlo intervals. Column b uses within-block differences,
which can have narrower intervals than the marginal estimates in column a.
Column c requires recovery in a Slider credible set and
CS delta lfsr below the selected cutoff. The script checks pooled counts against
the original by-K and PVE exports if those CSVs are present. Scripts 15 and 16
also accept magnitudes of 0.75 and 1.00 when present. The uniform-prior
RCC run produces separate plots in
`output/slider_small_delta/uniform_full/summary/figures`. To redraw these
locally from its synced summary, pass the summary directory as `input`
and its `figures` subdirectory as `output` to both plotting functions.

```r
source("script/figure_manuscript/16_small_delta_by_pve.R")
u <- "output/slider_small_delta/uniform_full/summary"
small_delta_by_pve(u, file.path(u, "figures"))
small_delta_by_pve(u, file.path(u, "figures"), causal_count = 1)
small_delta_by_pve(u, file.path(u, "figures"), by_sign = TRUE)
```

For a single true causal SNP, run the following from the project root in R.
The fitted component limit stays at L = 10. This writes a separate
`small_delta_by_pve_k1.pdf` and two CSVs with the same `_k1` suffix, preserving
the pooled outputs. Set `causal_count` to 2, 3 or 4 for another individual count.

```r
source("script/figure_manuscript/16_small_delta_by_pve.R")
small_delta_by_pve(causal_count = 1)
```

For the pooled figure split by the simulated sign of delta, call
`small_delta_by_pve(by_sign = TRUE)` after sourcing the same script.
The separate PDF and CSVs have the suffix `_by_sign`. Each causal SNP is
assigned its own sign, even if another SNP in the same locus has the
opposite sign. All methods use the same true SNPs. Negative delta uses
dashed lines and open symbols, positive delta uses solid lines and filled
symbols. In panel c the color and shape identify the CS lfsr cutoff.
The paired differences use the additive baseline within each sign group.

Run `Rscript --vanilla script/figure_manuscript/17_near_additive.R` from the
project root to regenerate `near_additive.csv` in the uniform results' figures
directory. The `main` rows are the historical strictly additive simulation.
The `uniform_full` rows compare methods on the rerun phenotypes, including the
matched `slider_npmle` fits from `previous_full`. Gain is relative to additive
SuSiE within a run. The last three columns partition the net change in recovered
causal SNPs by whether a method retained fewer, the same number or more CSs.
The sign groups describe the true deltas within one phenotype at fixed K.

The optional [matched additive run](../simulation_slider_small_delta/zero/README.md)
uses the same causal selection rule and seeds as the uniform run. It adds
only the missing zero point for all 16 combinations of K and PVE.

To change only the main figure after a full build, edit the panel functions
and run the following in R. This redraws from the local tables.

```r
source("script/figure_manuscript/build_all.R")
save_gtex()
collect_gtex_pdfs()
```

## Inputs and interpretation

- Both priors use `slider_fit_npmle_unimod/summaries/<prior>/vs_susie1.0`,
  including the agreement object, prior weights, CS case lists and multi-tissue
  members. The original one-to-one solver is loaded from
  `slider_fit_npmle_unimod/runtime/agreement_functions.R`. The functional
  sensitivity uses `output/slider_followup_inputs/ucsc_hg38/genomicSuperDups.bed`.
  SuSiE-MIX weights are read from `results_em/iteration_018/priors.csv`.
- Figure 2c counts gene–tissue pairs. Figure 2d and S37 count individual
  high-purity slider sets. Use `panel_group` in agreement_cs_details.csv.
  Matched (stored as `Replicated`) means a one-to-one match in the same data. For unmatched sets
  in regions where Slider reported more high-purity CSs, New requires both
  zero high-purity additive CSs and no SNP overlap with any reported additive
  CS. Additional includes every other set in these regions, including those
  that overlap only low-purity additive sets. The 76 unmatched CSs per prior
  in regions with equal or fewer slider sets are outside the panel.
- The NPMLE first column above zero in Figure 2c represents 1,810 pairs with
  1,956 CSs. Of those, 325 are New and 1,631 join 578 other sets in Additional.
  See agreement_panel_reconciliation.csv for each component and
  agreement_panel_by_tissue_group.csv for tissue counts at lfsr < 0.05.
- For compatibility with earlier analyses, the two logical columns
  `additional` and `new` in the underlying CS table retain their original
  meanings of unmatched in a region with a count increase and zero high-purity
  additive sets, respectively. Appendix H compares call fractions for no
  additive overlap and low-purity overlap only, excluding sets that overlap
  a high-purity additive set assigned to another match.
- The paired scores in `tables/cs/cs_membership.csv` from follow-up 65958480
  complete the 0.10 classifications for S37 and Appendix H. The script checks
  set identity, count, size, purity and class before using the recovered file
  when the complete scan summary and the compact RCC export are absent.
  The panel snapshot contains zero unknown scores in all 12 rows.
- To fill the full-scan 0.10 classifications for S38, run
  `Rscript --vanilla script/figure_manuscript/export_gtex_scores.R`
  from the susie_mix root on RCC. Sync `output/figure_manuscript/score_inputs/`
  to the laptop and run build_all.R. Update the S38 caption and Appendix H
  if the denominator changes.
- Expression uses all 490,509 fitted pairs per prior in
  `output/slider_expression/<prior>/gene_tissue.csv`. The script checks
  high-purity CS calls against `slider_cs_lfsr_lt_0.05/selected_cs.csv`
  for each gene and tissue. It ranks mean CPM separately for CSs and pairs
  with at least one high-purity CS. Without complete scores, S38a,b use
  the complete 0.01 and 0.05 curves alongside a dashed 0.10 curve from
  expression.html. That summary has its own ranks and slightly smaller
  denominators. expression_supplement_curves.csv records denominators and
  includes the same-subset 0.01 and 0.05 curves for verification.
- Cross-tissue estimates use shared gene–SNP leads with estimable sliders
  across all saved fits. A separate analysis uses regions with paired
  additive fits.
- These scripts update figures and tables. Manuscript prose and table cells
  are edited separately. Recheck them when inputs or thresholds change.

## Direction of the heterozygote deviation

For the NPMLE scatterplot use the [S40 export and drawing instructions](README_s40.md).
The donor count beside each tissue in S35d comes from the matched tissue donors
in the scan. The S35d dashed line marks 5% of prior mass at |δ| > 0.30.
The bottom tick uses the same weight and units as its neighbours. The
axis title supplies the percent sign. This guide is independent of the
S40 SNP-level lfsr cutoff.

The [current snapshot](../../output/figure_manuscript/figures/slider_gt_66106005_01/manifest.csv)
adds the NPMLE S40, genotype sensitivity results and case evidence from RCC jobs 66106005 and 66127123.
The manuscript checkout uses `figures/gtex/lead_direction.pdf`. The build reads the per-lead NPMLE RDS.
Keep the earlier unimodal workflow separate when redrawing S40.

The `slider_gt_65958480_06` manuscript snapshot includes this S35d update
and the all-member sign comparison in the GTEx Results, Discussion and
supplement. Its manifest records the corresponding case-analysis script,
input inventory and concordance table. See the
[case review workflow](../analysis/case_studies/README_gtex_case_review.md)
for the distinct definitions of CS and SNP recurrence.

The sign panel formerly in S39b is now Figure 2g. For a standard redraw
run `04_sharing.R` with the default `sharing` directory before
`06_gtex_figure.R`. The separate verification run used
`output/figure_manuscript/visual_65958480_01/sharing` as the optional
argument to `04_sharing.R`. All nine CSVs agreed with the earlier run.
The source `shared_lead_signs.csv` records the allele-oriented variant,
gene and posterior estimate in every evaluable cell. The 138 signs
are SNP-level calls below 0.05. A dot means an estimable lead missed
that threshold. An empty cell has no estimable lead for the pair.

S42 was independently rebuilt via `23_gtex_followup.R visual_65958480_01`.
In `summary/analysis/gtex_figures_visual_65958480_01/histogram.csv`,
`n` counts sets drawn, `excluded_fixed` counts sets removed using
`fixed_n` from the verified CS-level export and `pct` sums to 100
per panel. The displayed denominators are 153, 134, 1,277 and 1,275.
The exclusion applies only to S42a–d. It leaves Figure 2d and the
full-scan expression panels unchanged.

The original unimodal panel uses aggregate data. The two inputs lead_signs.csv and lead_magnitudes.csv summarize the
unimodal lead cache. The script verifies integer counts against the
archived lead summaries. The threshold applies to the lead SNP.
To refresh these inputs with the unimodal lead_effects object on RCC run

```r
source("script/analysis/slider_lead_direction.R")
source("script/figure_manuscript/08_lead_direction.R")
x <- slider_lead_direction(lead_effects)
save_direction_inputs(x)
build_direction()
```

## Main Figure 3 and Supplementary Figure S48

Run `Rscript --vanilla script/figure_manuscript/25_case_loci.R plot/manuscript/case_recheck_01` from the root using a fresh destination. Base R with Cairo is sufficient. The driver checks the aggregate input tables, writes PDF and 300 dpi PNG figures and makes a portable copy with five CSV files. From the output directory, run `Rscript --vanilla CYP4F11.R my_panel` to redraw only the requested multi-tissue map, or source that file in RStudio. The embedded table includes all displayed variants. The manuscript uses case_loci.pdf and cyp_tissues.pdf. The separate map adds the adrenal SNP-first MIX L2 row for comparison. See the [release record](../../output/figure_manuscript/figures/slider_gt_cases_01/README.md).

## Supplementary Figure S49 and per-region counts

Run `Rscript --vanilla script/figure_manuscript/24_gtex_cases.R plot/analysis/gtex_loci_66173564_02`
from the project root with data.table, Cairo and Arial. Choose a fresh directory for each run.
This is a separate entry point from build_all.R. The sources for the three panels and the regional counts
are recorded in [inputs.csv](../../plot/analysis/gtex_loci_66173564_01/inputs.csv).
The figure uses both priors for the L1TD1 singleton in nine tissues, and conditional component log BFs
from RCC job 66127123 for TSKS and MYLK4. A second export is unnecessary for this figure.
Check [regional_counts.csv](../../plot/analysis/gtex_loci_66173564_01/regional_counts.csv) for the count
of regions with more slider sets, the gross number of extra sets, the subset without a CS lfsr call, and the
sensitivity analysis restricting all within-set posterior mass to SNPs eligible for a free slider.
Copy the checked gtex_cases.pdf to figures/gtex in the Slider_GTeX manuscript when updating the draft.
See [the revision manifest](../../output/figure_manuscript/figures/slider_gt_66173564_01/manifest.csv)
for manuscript, review, source and previous PDF hashes.
