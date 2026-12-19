# GTEx manuscript figures

Start in the `susie_mix` root. The scripts read the archived analyses. They use
base R graphics and Cairo for embedded fonts. The data.table package is optional.

```sh
Rscript --vanilla script/figure_manuscript/build_all.R
```

The eight PDFs for the paper are collected in `output/figure_manuscript/figures`.
The source tables and standalone panels remain in the sibling directories.
To refresh the eight PDFs in a manuscript checkout, append the path to that
checkout as the only argument to build_all.R. This replaces the corresponding
files in its figures/gtex directory and leaves the LaTeX unchanged.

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
| 01_priors.R | Figure 2a and S35. Edit prior_examples, prior_palette and prior_cut. B and C use strict one-sided tails at 0.30. D ranks both estimates by the NPMLE two-sided tail mass. The code checks the MD5 against the weights recorded by the scan. |
| 02_agreement.R | Figure 2c,d and S36–S37. Counts include double zeros. Matching is rerun after filtering both models at purity > 0.5. |
| 03_expression.R | Figure 2e and S38. Change the unit or cutoff in plot_expression_panel. The main plot uses one observation per CS, 20 bins and the 0.05 threshold. |
| 04_sharing.R | Figure 2f and S39. Edit sharing_pairs to select the main and supplementary scatterplots. Panel c uses all pairs with at least two estimable tissues per prior as the denominator. |
| 05_enrichment_sensitivity.R | TSS block bootstrap and exclusion analyses for the CS comparisons. |
| 06_gtex_figure.R | Figure 2 layout, titles, dimensions, schematic in panel b and SuSiE-MIX step-18 coding weights. |
| 07_gene_and_lead_checks.R | Gene-level agreement, changed leads stratified by CS lfsr, block intervals and the highlighted-point check. |
| 08_lead_direction.R | Figure S40. Heterozygote midpoint, sign agreement and effect magnitudes for unimodal leads. |
| 09_direction_stress.R | Figure S41. Deviation at the causal SNP under additive count means, call yield and sign agreement. See [the simulation instructions](../sim/README_direction_stress.md) for the pilot. Call save_stress_inputs() and save_stress_example() after a new pilot. The latter replays the phenotype draws and checks the archived deviations without refitting. |
| 14_likelihood_cases.R | Separate case review. Run script/analysis/slider_likelihood_extremes.R first, then 14 to create the index. The optional R package qpdf appends available regional plots. |
| export_gtex_scores.R | Small RCC export for the two figures that need complete 0.10 classifications. |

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
  Replicated means a one-to-one match in the same data. For unmatched sets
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
- Every additional and new CS has an exact score at both thresholds. Some
  other CSs lack 0.10 classifications locally. Unknown rates remain NA.
  Bounds in agreement_cs_rates.csv and agreement_enrichment.csv are logical
  limits on missing status. Bootstrap intervals are in
  `sensitivity/enrichment_sensitivity.csv`.
- To fill all 0.10 classifications, run
  `Rscript --vanilla script/figure_manuscript/export_gtex_scores.R`
  from the susie_mix root on RCC. Sync `output/figure_manuscript/score_inputs/`
  to the laptop and run build_all.R. The scripts read complete delta_summary.rds
  files when available, then the five-column exports. No fits are rerun.
  Update the S37 and S38 captions and Appendix H when using complete scores.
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

The two inputs lead_signs.csv and lead_magnitudes.csv summarize the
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
