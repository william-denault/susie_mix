# GTEx manuscript figures

Start in the `susie_mix` root. The scripts read the archived analyses. They use
base R graphics, Cairo for embedded fonts and the jsonlite package to read the
numeric arrays in expression.html. The data.table package is optional.

```sh
Rscript --vanilla script/figure_manuscript/build_all.R
```

The six PDFs for the paper are collected in `output/figure_manuscript/figures`.
The source tables and standalone panels remain in the sibling directories.
To refresh the six PDFs in a manuscript checkout, append the path to that
checkout as the only argument to build_all.R. This replaces the corresponding
files in its figures/gtex directory and leaves the LaTeX unchanged.

## Editing the figure

| Script | Contents |
| --- | --- |
| 01_priors.R | Figure 2a and S35. Edit prior_examples, prior_palette and the heatmap labels. The code checks the MD5 against the weights recorded by the scan. |
| 02_agreement.R | Figure 2c,d and S36–S37. Counts include double zeros. Matching is rerun after filtering both models at purity > 0.5. |
| 03_expression.R | Figure 2e and S38. Change the unit or cutoff in plot_expression_panel. The main plot uses one observation per CS, 20 bins and the 0.05 threshold. |
| 04_sharing.R | Figure 2f and S39. The editable sharing_pairs list selects the main and supplementary scatterplots. |
| 05_enrichment_sensitivity.R | TSS block bootstrap and exclusion analyses for the CS comparisons. |
| 06_gtex_figure.R | Figure 2 layout, titles, dimensions, schematic in panel b and SuSiE-MIX step-18 coding weights. |
| 07_gene_and_lead_checks.R | Gene-level agreement, changed leads stratified by CS lfsr, block intervals and the highlighted-point check. |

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
- The matched analysis uses comparable gene–tissue pairs. Additional means
  unmatched in a region with more high-purity slider sets. New means no
  high-purity additive set in that region. The two groups are nested.
  The enrichment divides the call fraction for no additive overlap at any
  purity by that for low-purity overlap only. Unmatched sets with a competing
  high-purity overlap contribute to neither side.
- Every additional and new CS has an exact score at both thresholds. Some
  other CSs lack 0.10 classifications locally. Unknown rates remain NA.
  Bounds in agreement_cs_rates.csv and agreement_enrichment.csv are logical
  limits on missing status. Bootstrap intervals are in
  `sensitivity/enrichment_sensitivity.csv`.
- On RCC, run **only** `Rscript --vanilla script/figure_manuscript/02_agreement.R`
  from the analysis root to obtain all exact paired rates if both
  `summaries/<prior>/delta_summary.rds` files are present. The reader selects
  the full data automatically. Check that unknown is zero for every row in
  `output/figure_manuscript/agreement/agreement_cs_rates.csv` before updating
  the table in Appendix H. Run 05 again to obtain the corresponding intervals
  if the annotation BED is available. No refitting is required.
- Expression uses the full eligible scan in the supplied `expression.html`.
  Eligibility includes capped fits with absolute final ELBO change below
  0.001. The script reads the aggregate counts and checks 0.01 and 0.05 by
  tissue and prior against the selected CS list after the nine positive
  gene–tissue exclusions from the RCC audit. The exclusions are specific
  to this release. Refresh them and the HTML together for a new scan.
- Cross-tissue estimates use unforced, shared lead gene–SNPs across all saved
  fits. The alternative rules use formally converged fits and paired regions.
  If `output/slider_elbo_all/elbo_increments.csv` is available, the sharing
  script also checks the final-increment rule.
- These scripts update figures and tables. Manuscript prose and table cells
  are edited separately. Recheck them when inputs or thresholds change.
