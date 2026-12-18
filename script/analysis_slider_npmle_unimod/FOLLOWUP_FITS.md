# How the follow-up compares credible sets

Each comparison uses one gene, one tissue, SuSiE 1.0 (`susie_add`) and one Slider prior (`fit_slide_prior`). The two comparisons reuse the additive fits. Keep their estimates separate. A valid, fitted region with zero reported credible sets (CSs) stays in the audit denominator. Missing files, QC skips, missing CS results, and invalid fits have unknown counts. The audit identifies nonconverged fits, including Slider iteration caps.

For each scope, filter first and match again. All reported CSs are eligible in the unrestricted scope. The high-purity scope requires minimum absolute correlation **strictly greater than 0.5** on both sides. A missing purity makes the affected fit unavailable for this scope. A Slider CS can therefore be new in the high-purity scope and shared among all reported sets.

An eligible pair of fits must have identical GRCh38 variant sets and matching samples. Compare ordered IDs when present on both sides, otherwise require equal known counts (`counts_match_ids_unavailable`). Equal counts alone cannot guarantee identical donors. Compare chromosome, position, REF, ALT and build after removing a validated PLINK counted-allele suffix. Reorder the full vectors by these IDs.

Within eligible fits, the existing agreement algorithm maximizes the number of one-to-one matches sharing at least one SNP, then total Jaccard similarity. The `pair` index is local to gene, tissue, prior and scope. Overlap alone cannot establish biological identity.

| Class | Interpretation |
|---|---|
| `shared` | Selected one-to-one overlapping CSs |
| `unmatched_overlap` | A CS with at least one overlapping counterpart but no assignment, as in a split or merge |
| `non_overlapping` | Both models report CSs, and this CS shares no SNP with any opposite CS |
| `new` | Slider CS in a region with zero eligible additive CSs |
| `lost` | Additive CS in a region with zero eligible Slider CSs |
| `unpaired` | The other fit is unavailable or fails comparability checks |

`additional` marks unmatched Slider CSs where Slider reports more sets. If both models have unmatched CSs this can exceed the net increase. For `clean_additional`, every additive CS must also have a match. Check `degree` for possible splits. The lead is the maximum component alpha inside a CS. Exact ties are flagged, and `changed_lead` is unknown for such pairs and unmatched CSs.

`extra_disjoint` is a clean additional Slider CS that shares no SNP with an additive CS in a region with at least one additive CS. This separates extra signals at already detected regions from `new` signals and possible splits.

For each reported set, use the component indexed by `sets$cs_index` and its entire saved alpha row, including probability outside the CS. A separate tested-SNP mask prevents absent variants from entering an unpaired fit's background. The coloc input is the saved natural-log `lbf_variable` row. For Slider, require the fixed discrete prior and the model's explicit beta and delta integration marker. This includes the fitter's additive fallback for count-forced variants. No second averaging over delta is applied.

Check SNP order, finite BFs, the saved SNP prior, agreement between normalized prior-weighted BFs and alpha, and the saved component normalizer when present. A failed check withholds that row of BFs and records `lbf_status`. Its valid alpha can still enter enrichment. No BFs are inferred from PIPs.

## Check denominators before running

From the project root, run `Rscript --vanilla script/analysis_slider_npmle_unimod/followup_inventory.R`. This optional check only needs the two completed `agreement_summary.rds` files and the frozen agreement helper. It verifies the saved matching, repeats the assignment on the high-purity subset, and writes `output/slider_followup_inventory.csv`.

Each row describes one prior and scope. A region is a gene and tissue. The `total_*` counts include unpaired CSs. The four Slider classes within comparable regions sum to `comparable_slider`. The additional counts overlap these classes. Each shared pair counts once. The saved lead counts cannot resolve ties until the full fits are read. These counts describe the available comparisons before annotation and GWAS coverage checks.
