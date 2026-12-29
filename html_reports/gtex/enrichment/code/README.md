# Functional enrichment report for the GTEx Slider analysis

Run the reporting add-on from the project root after the standalone enrichment verification succeeds.

```bash
cd /project2/mstephens/wdenault/susie_mix
unzip -o "$HOME/slider_enrichment_report_rcc.zip"
bash job/slider_enrichment_report.sh submit
bash job/slider_enrichment_report.sh status
```

Transfer **slider_fit_npmle_unimod/summaries/enrichment_report/slider_enrichment_report.zip** after the report job completes with exit code 0. Extract it before opening `index.html`. The PDF contains all figures. Individual vector PDFs, PNGs where Cairo is available, the summary CSVs, selected inputs, R code and session details are included. Leave the raw data, intermediate blocks and original fitted models on RCC.

The source is the run named by `slider_fit_npmle_unimod/summaries/followup/enrichment/latest_verified.txt`. A separate `submit both` reads the verified combined run after coloc finishes, with output under `enrichment_report/both/`. The report only analyzes enrichment. It never submits or changes any fine-mapping or follow-up job. A failed report leaves the last successful ZIP intact. Check that the successful job ID in the status output matches the submitted job.

## Reporting choices

* NPMLE versus SuSiE 1.0 is primary. Both the unimodal prior and the minimum absolute correlation filter strictly above 0.5 are sensitivity analyses. The filtered analysis rematches CSs. Do not pool the repeated additive baselines across priors. The original run summary counts method comparisons.
* Each binary annotation difference is displayed in percentage points. Continuous scores retain annotation units. In `tables/pooled_effects.csv`, columns without the display prefix retain their original units. The left group is always listed first. Counts refer to the metric actually shown. A paired result counts pairs on both sides. The within-region comparison counts gene-tissue regions.
* A component's full score is the sum of alpha times annotation over all tested variants. The matched shift subtracts the additive score from Slider. A full score requires all tested SNPs to be annotated. A conditional score renormalizes over measured variants that meet the source coverage threshold. Unassayed MPRA variants are missing. Check the input settings and coverage before interpreting a conditional result.
* Excess is the posterior score minus the mean annotation across measured SNPs in the local window. The pooled comparison across all comparable regions includes gains and losses. The additional comparison uses only Slider on both sides. Additional CSs are unmatched signals in regions with more Slider CSs. Clean additions require every additive CS to have a match. Disjoint additions are clean additions with no overlap. New means no additive CS in a comparable region. Non-overlapping means additive sets exist but none overlap the Slider set. These labels can intersect. See `enrichment_contrasts.csv` for unmatched overlaps.
* The original analysis computed pointwise 95% percentile intervals by resampling genomic loci jointly. Tissue rows are descriptive. No multiple-testing correction is applied. Intervals require two contributing loci on each side and 90% finite bootstrap draws. A missing estimate or interval is never imputed as zero. Local backgrounds do not fully control allele frequency, distance to TSS, linkage disequilibrium or assay selection.
* The new direct lead comparison uses the pooled mean paired full-alpha shift in changed-lead pairs minus that in same-lead pairs. Tied leads and pairs without full coverage drop out. Each eligible matched pair receives equal weight. Each bootstrap draw samples the union of contributing loci with replacement and carries all their pairs together across tissues and both lead groups. The original seed and number of draws are used. `changed_minus_same.csv` records the two means, pair and locus counts, difference, finite draws and interval. A larger shift in one group is descriptive of the fitted signals and does not establish a causal effect of changing the lead.
* The changed-lead annotation comparison uses only pairs of untied, measured leads. For binary tracks the net difference is (gains minus losses) divided by eligible pairs. The gain, loss and equal counts appear in `lead_gains_and_losses.csv`. For continuous tracks they denote directions of change.
* PIP fold enrichment is the annotated fraction in a PIP bin divided by the measured background fraction across bins. Each comparable SNP-gene-tissue observation counts, including fits without CSs. Exact PIP 1 has its own bin. Pooled intervals apply to the fold difference. Inspect the hit and measured counts for sparse bins.
* The separate MPRA plot counts each assayed variant once per tissue and cell line at its maximum PIP across eligible genes. K562 and HepG2 are proxies for blood and liver. Tier 1 is nested in the combined tiers. These descriptive rates do not apply to all variants. DNase clusters pool cell types. Segmental duplications can reflect structural context and do not directly indicate functional improvement.

## Reproduction

The scripts use R 4.2 or later with base graphics. The optional data.table package speeds up reading the matched pairs. No network access is needed. The Slurm launcher uses Python 3 from the system for the ZIP. For a direct run with the full verified source and an unused destination directory, use

```bash
Rscript --vanilla script/analysis_slider_npmle_unimod/enrichment_report/report.R \
  "$(cat slider_fit_npmle_unimod/summaries/followup/enrichment/latest_verified.txt)" \
  ./my_enrichment_report
```

The large per-pair input stays in the source run. Only the derived lead contrast and compact source summaries are copied. The report can display the original summary contrasts when the pair file is absent. The direct lead-group comparison then remains unavailable.
