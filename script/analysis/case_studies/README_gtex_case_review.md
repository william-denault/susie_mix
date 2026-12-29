# GTEx case studies and recurrence

## DNase overlap at changed leads

The [RCC workflow](../credible_sets/tissue_dnase/README.md) reuses the 875 NPMLE and 865 unimodal pairs from `lead_dnase_65958480_02`. It separates the full posterior mass from the lead-only score. See the [manuscript release](../../../output/figure_manuscript/figures/slider_gt_dnase_01/README.md) for the pooled replication and tissue-matched lead check. The posterior analysis with tissue-matched tracks needs the original fits.

[Open the case explorer](../../../html_reports/cases/index.html) or [all HTML reports](../../../html_reports/index.html). Keep the HTML folder within the checkout. Detailed plot links refer to the local archives. The shortlist and both multiple-effect PDFs can also be opened independently.

## Changed leads and CYP4F11

The [paired lead explorer](../../../html_reports/gtex/lead_dnase/index.html) and [CYP4F11 review](../../../html_reports/gtex/lead_dnase/CYP4F11.pdf) use saved GTEx v8 results. No refitting is required. From the project root, these are the commands for the published IDs on a clean checkout.

```sh
Rscript --vanilla script/analysis/credible_sets/lead_dnase.R lead_dnase_65958480_02
Rscript --vanilla script/analysis/case_studies/cyp4f11.R cyp4f11_65958480_01
python -B script/plot/analysis/gtex_lead_review.py gtex_lead_review_65958480_02
python -B script/maintenance/collect_html_reports.py
node script/plot/analysis/test_gtex_lead_review.cjs
```

The two R scripts use data.table and digest. The PDF driver uses pypdf and reportlab. The first three commands refuse to overwrite their own runs. For new IDs, update D and C in the plot driver and the versioned source path in the HTML collector. The [R input hashes](../../../enrichment/comparison/lead_dnase_65958480_02/inputs.csv), [locus hashes](../../../summary/analysis/cyp4f11_65958480_01/inputs.csv) and [report manifest](../../../plot/analysis/gtex_lead_review_65958480_02/manifest.csv) identify the exact sources. The original scan counts and original 46-page casebook stay unchanged.

The primary comparison uses the published one-to-one matches at purity above 0.5 in each method. Matching precedes the exclusion of ties and same leads. Check each binary lead indicator at the one-based GRCh38 position against the half-open pooled DNase BED and validate the 16 archived RCC contrasts. Gain and loss are paired transitions. Differences and intervals use the archived small-sample correction and a sandwich estimate clustered by the 1-Mb TSS block. Drop missing TSS distances only for TSS statistics. Untied changes cover 875 NPMLE and 865 unimodal pairs. Alternative definitions and the flow of pairs appear in [summary.csv](../../../enrichment/comparison/lead_dnase_65958480_02/summary.csv) and [flow.csv](../../../enrichment/comparison/lead_dnase_65958480_02/flow.csv). Each prior reuses the same GTEx donors. Subgroup intervals are exploratory.

The duplication sensitivity analysis excludes a pair if any member of either set overlaps a duplication. For the separate full-component endpoint, [mass.csv](../../../enrichment/comparison/lead_dnase_65958480_02/mass.csv) retains the original RCC calculation that conditions on nonduplicated variants. The raw full_A columns in changed.csv are always unmasked. Pooled peaks are shared across tissues.

For CYP4F11, compare exact GRCh38 SNP identifiers including counted allele. The additive and Slider exports include low-purity sets. MIX uses retained SNP-first iteration 18 sets. The 20-tissue profile conditions on chr19:15,934,939 leading a high-purity set under each prior. The beta column comes from NPMLE only. Intervals and lfsrs on page 2 are SNP-level summaries. The final three pages reuse pages 28–30 of the archived revision 04 casebook with new page numbers. The two additional thyroid SNPs occur together in adrenal Slider L2, and neither belongs to a thyroid additive set. The paired fits cannot establish that the nonlinear effect at one SNP caused a second effect to be detected.

## Reading the current casebook

The [four-case PDF](../../../html_reports/cases/four_cases.pdf) takes the first four pages from the full casebook. CKS1B illustrates a recessive-like singleton, ZNF205 a change in SNP priority, TSKS an extra signal and MDGA1 a shared lead across tissues.

Revision 04 uses the same 13 columns on all 38 regional pages, including low-purity SuSiE sets where present.
The [casebook](../../../html_reports/cases/shortlisted_cases.pdf) also contains seven shared-lead profiles and the TSKS comparison.
Pages with several tissues use a separate layout. The illustrated tissues follow decreasing absolute NPMLE posterior mean δ at the
shared lead SNP. The figures use the unrounded estimates with the counted allele held fixed.

- Component LBF is the natural log of the conditional Bayes factor for one fitted effect, averaged on the BF scale over all candidate SNPs with their fitted prior weights. The 95% CS is a posterior summary of the effect. Restricting the BF to those SNPs would change its definition. The lead LBF uses the displayed SNP only. The δ lfsr addresses a different question about the direction of the departure from additivity.
- 2ΔELL is twice the change in expected log likelihood for the whole region, Slider minus SuSiE 1.0. Scores come from the two agreement likelihood audits and are checked against the saved regional exports where possible. Positive values favour Slider in sample. They have no calibrated likelihood-ratio test reference here.
- DNase denotes overlap of the displayed lead with a pooled ENCODE cluster in the [hg38 BED](../../../output/slider_followup_inputs/ucsc_hg38/wgEncodeRegDnaseClustered.bed). Check BED start < one-based lead position ≤ BED end. The renderer cross-checks available lead indicators against the four-method enrichment scores. A tied lead can have a different annotation from another tied member.
- Overlap identifies shared SNPs. The last column gives the SuSiE component and the absolute lead distance. Use a matched high-purity set when available. Otherwise use the nearest high-purity SuSiE lead, falling back to the nearest low-purity lead only if none passed. The fallback is a distance reference alone. A dash indicates no reference. Historical lead-distance CSVs retain their original matching conventions.

KANK3 failed in the original additive scan at gene level (chunk 122). The [one-job RCC instructions](kank3_additive/README.md)
cover inspection of the original exception and the testis-only refit using the two archived Slider fits.
The bundle does not replace any of the original scan files or change the set of comparable regions.

## Updating the KANK3 and L1TD1 reports

The [KANK3 sheet](../../../html_reports/cases/KANK3_testis.pdf) and [five-page L1TD1 report](../../../html_reports/cases/L1TD1.pdf)
use a [local audit](../../../summary/analysis/focal_loci_66173564_01/README.txt) derived independently of the second export.
The original additive error was PLINK exit 127. For KANK3, [the validator](kank3_review.py) reads `summary/analysis/kank3_additive_66191108/review.zip` directly. It checks the matched IDs flag, the 211 donors, the 2,491 ordered SNPs in each fit, both score differences, the saved Slider evidence and the 27 historical additive members. The regional tracks use the numerical refit export. The genotype plots retain the original NPMLE conditional expression for the same leads. The second page compares the [five L2 SNPs](../../../html_reports/cases/KANK3_L2_pips.csv) and all five components. The archived additive result is unchanged.
L1TD1 opens with nine tissues sharing a singleton, followed by blood vessel, breast, salivary gland and lung.
Page 3 compares SNP membership in breast across all three fits. It tracks the exact four-SNP set using
unordered GRCh38 identifiers and high-purity sets rather than assuming component labels match across tissues.
Both Slider priors report this set in seven tissues. SuSiE 1.0 reports it in four. Donors can contribute to multiple tissues.
Each lfsr conditions on the SNP or set indicated.
A large association log BF alone cannot establish the mode of inheritance.

The [side-by-side comparison](../../../html_reports/cases/shortlist.html#focal) covers both KANK3 sets and
13 L1TD1 sets in the six tissues targeted for export. The generator verifies the same SNP led the same component
under both Slider priors at all 15 tissue-specific signals. Membership differs for L1TD1 L2 in adipose tissue and skin.
The [table](../../../html_reports/cases/KANK3_L1TD1.csv) preserves both CS sizes, lead PIPs, ties, fixed masses and
CS lfsrs. KANK3 unimodal CS lfsrs are 0.0758 and 0.4136 in the matched export.
The synced RCC export for job 66173564 passed validation. Both source tables match the pasted RCC output.
The [validation inputs](../../../summary/analysis/validated_lbf_66173564_01/inputs.csv) identify the data sources.
The [casebook manifest](../../../plot/analysis/gtex_shortlist_66173564_04/manifest.csv) records each input and output hash.

From the project root, copy the RCC output directory `summary/analysis/case_lbf_66173564` to the same local path.
The two files required are `sets.csv` and `regions.csv`. Keep `targets.csv` and `COMPLETE` with them when available.
Keep the KANK3 review ZIP at the path above. Retain job 66127123 in its original folder. No refitting is needed. Use Python 3.11 or newer with pypdf and reportlab,
Node and pdftoppm. These commands read local files only.

```sh
python -B script/plot/analysis/refresh_case_lbf.py --check
python -B script/plot/analysis/refresh_case_lbf.py
```

The check expects 12 pairs, 24 region comparisons and 61 component records, including 15 additive and 23 per Slider prior.
The second command reconciles the archived scan, checks the log BF identity, preserves the original 1,951 entries, and
uses the separate validated summary with 2,012 component records and 429 paired comparisons per prior. The casebook adds one additive component for 2,013 total and one comparison per prior flagged `matched_refit`, for 430 pairs with scores per prior. It refreshes the
extension gallery, gain examples, offline lookup and shortlisted PDFs. A fresh rendering can use `--revision 5`. Revision 04 also regenerates the visual gallery, heatmap and five-case booklet.
The build verifies the manifests and tests the published links, rows and filters.
The [gain gallery](../../../html_reports/cases/gains.html) includes both Slider priors for KANK3 when available.
The [searchable table](../../../html_reports/cases/shortlist.html#lookup) includes the low-purity sets, too.

To reproduce the local review before the second export, the commands below show the original run IDs. Use new IDs
for new runs. The pinned tables are in `script/plot/analysis/gtex_case_inputs.py`. Preview mode stops when the second
export is present. It includes only verified job 66127123 log BFs.

```sh
python -B script/analysis/case_studies/focal_loci.py focal_loci_66173564_01
python -B script/plot/analysis/refresh_case_lbf.py --preview --revision 3
```

## Casebook and native log Bayes factors

[Browse the 46-page collection](../../../html_reports/cases/shortlist.html) or
[open the KANK3 sheet](../../../html_reports/cases/KANK3_testis.pdf).
The [page crosswalk](../../../html_reports/cases/shortlisted_cases.csv) identifies the original report and page for each view.
The five focal pages lead the collection, followed by KANK3 and the remaining illustrated examples.
The sixth page shows the matched KANK3 refit. Its β estimates come from job 66106005 for the same two leads.

RCC job 66127123 exported 419 targeted gene–tissue pairs. Fifteen TSKS tissues had no reported component in any fit.
The first export alone contained 1,951 components at 404 pairs, including low-purity sets. Of its 419 pairs, 418 were comparable to SuSiE 1.0 for each prior. The current [fit scores](../../../html_reports/cases/case_fit_scores.csv) include both exports and the testis refit.
Score differences are descriptive and the cases were selected. A saved association log BF conditions
on other fitted effects. The component integrates over candidate SNPs and the lead entry uses the selected SNP.
Neither measures evidence for non-additivity. In the illustrated review, high-purity matches use the
existing assignment and a low-purity comparison is labelled explicitly when its lead is identical.
A dash in a log BF column indicates missing evidence. Reconstructed values have a dagger.

Run these from the project root with Python 3.11+, pypdf, ReportLab, pdftoppm and Node.
The examples below reuse the validated inputs and write new output directories. For new data, first
run `python -B script/analysis/case_studies/validate_native_lbf.py <new_label>` and update the
input paths in the figure drivers. The published validation is [here](../../../summary/analysis/validated_lbf_66127123_01/counts.csv).
The published run used the sources in `BOOKS` and the [casebook manifest](../../../plot/analysis/gtex_shortlist_66127123_01/manifest.csv).
Update `BOOKS`, `FIRST` and `EXT` if using new gallery versions.

```bash
python -B script/plot/analysis/gtex_visual_cases.py gtex_cases_65958480_01 gtex_leads_65958480_01 gtex_cases_visual_66127123_03
python -B script/plot/analysis/gtex_case_extensions.py gtex_case_extensions_65958480_02 gtex_case_extensions_66127123_02
python -B script/plot/analysis/gtex_gain_examples.py gtex_gain_examples_65958480_01 gtex_gain_recurrence_65958480_01 gtex_gain_examples_66127123_02
python -B script/plot/analysis/gtex_case_review.py gtex_cases_65958480_01 gtex_leads_65958480_01 gtex_cases_visual_66127123_03
python -B script/plot/analysis/gtex_case_matrix.py gtex_case_matrix_65958480_01 gtex_case_matrix_66127123_03
python -B script/plot/analysis/gtex_shortlist.py gtex_shortlist_66127123_02
node script/plot/analysis/test_gtex_shortlist.cjs
```

## How the counts differ

The archived scan covers 27 tissues with purity above 0.5. The primary calls use δ lfsr below 0.05. The results in `summary/analysis/gtex_cases_65958480_01/` use the following units.

| Table | Unit and denominator |
|---|---|
| `sets.csv` | One retained Slider CS in a gene and tissue with at least one CS or lead call. Includes other sets in that pair. SuSiE 1.0 counts are missing when no comparable analysis exists. The lead gap is measured in bp only for one retained CS per model. |
| `multiple.csv` | One gene and tissue with at least two significant CSs. There are 38 NPMLE and 29 unimodal pairs, each with two distinct called leads. The PDFs follow this order within prior. |
| `concordance.csv` | One prior, SNP inclusion rule and lfsr threshold. Eligibility requires an estimable SNP δ in ≥2 tissues satisfying the inclusion rule. Recurrence requires ≥2 calls. Sign agreement requires every called tissue for that gene and oriented SNP to agree. |
| `recurrent.csv` | One recurrent gene–SNP pair at 0.05, irrespective of lead status. The recorded lead can be tied. |
| `qualifying_tissues.csv` | One SNP-level call contributing to a recurrent pair. Multiple SNPs can belong to the same CS. The duplication column counts CS members in the annotated regions where available. |
| `inputs.csv` | Relative paths and MD5 values of the numerical inputs used by the R code. |

The NPMLE scan has 31,895 retained sets, including 1,612 CS-level calls. The unimodal scan has 31,882 and 1,428. This uses the full scan. Counts in four-model comparisons require comparable results for the same gene and tissue. Recurrence is counted within a gene, with the counted allele unchanged. For overlapping CSs the archived member table selects a component by inclusion probability before assessing direction. At 0.05 the 3,935 recurrent NPMLE pairs represent 211 genes and 3,577 SNPs. Their 49,083 tissue comparisons share genes, variants and donors.

## Which lead changed?

The [distance table](../../../summary/analysis/gtex_leads_65958480_01/lead_distances.csv)
adds one row for each of the 4,245 Slider sets in the case review, including
sets in regions without a comparable SuSiE fit. The original tables stay
unchanged. For each high-purity one-to-one match, `gap_bp` is the absolute
difference in GRCh38 positions of the two CS leads. Where there is one
retained SuSiE set and two Slider sets, measure both gaps from that same
SuSiE lead. Only the row with `matched=TRUE` describes a shift within a
matched signal. No nearest-SNP match is imposed for an unassigned Slider
set with several high-purity additive candidates. A missing gap is unknown
or inapplicable. Zero means equal genomic positions.

For other sets, `low_gap_bp` gives the distance to a low-purity SuSiE lead
if the CSs overlap. Use the original assigned precursor when present,
otherwise maximize Jaccard overlap and then the intersection size.
`low_assigned` distinguishes these comparisons. Distances and lead membership
are checked against the original CS member lists and pairwise overlap export.
The HTML shows tie flags and allows filtering by a minimum matched gap.
Its untied option requires known, unique leads on both sides for every
displayed high-purity comparison in the region.

Among NPMLE regions with at least one high-purity Slider CS with δ lfsr
below 0.05, 822 of 828 one-to-one regions and 64 of 67 one-to-two regions
had a matched pair. Respectively 36 and 3 matched leads were separated by
at least 10,000 bp, including ties. This cutoff is a browsing aid.

## The count matrix and the current selection

The [clickable heatmap](../../../html_reports/cases/matrix.html) reproduces
all 48 cells for the 398,256 comparable regions. Select a cell to see its
gene–tissue pairs. The list excludes only the 374,320 pairs without either
high-purity CS. Original plots exist for 3,450 regions. The five-page
[case booklet](../../../html_reports/cases/five_cases.pdf) combines CKS1B,
ZNF205, TSKS, MDGA1 and TEKT3. The booklet preserves the vector figures,
renumbers pages, and records its [inputs](../../../plot/analysis/gtex_case_matrix_66173564_04/manifest.csv).

The [matrix](../../../summary/analysis/gtex_case_matrix_65958480_01/matrix.csv)
counts each gene–tissue pair once per criterion. Across the 25,875 Slider
sets, 1,307 CS calls represent 1,277 regions. Of those, 223 have a CS call
with |lead posterior mean δ| > 0.42 on that set. They include 115 increases
in set counts, 108 unchanged and no decreases. The exploratory stricter
screen requires the same set to have a unique Slider lead with PIP ≥ 0.50,
at least ten donors per genotype, no zero counts and no member in a segmental
duplication. Twelve regions qualify, ten on the diagonal. This is a browsing
filter, not a requirement for the illustrated cases. In particular, TEKT3
L2 has a PIP of 0.463 and ZNF205 has a lead δ of +0.342.

The [case list](../../../summary/analysis/gtex_case_matrix_65958480_01/cases.csv)
uses the archived 23,265 one-to-one high-purity matches. The largest shift
per region excludes tied leads by default. There are 875 untied changes
in 869 regions. The wider definition includes 1,525 changes in 1,509 regions.
The matched pair with the largest shift and the set meeting a δ filter
can be different sets. For the 16,493 sets with local lead details, the
display uses the archived component record where available and the shared
member export otherwise. Missing lead fields stay blank. CS lfsr is available
for every retained set. In the table the job flag refers to the 419-input
target list, independent of whether the export has finished.

The graphics read the ring and centre colours embedded by
`script/analysis_slider_npmle_unimod/case_panels.R`. They recover CS labels
in printed order and remap rings, labels and boxes to a distinct colour per
Slider set. High-purity matched pairs share a colour. Unpaired additive
sets use muted outlines. Each plotted lead is checked against its SNP
lfsr and sign. The red or blue centre marks a positive or negative SNP call.
Dark centres denote other SNPs or the additive model. The symbol is
repeated next to the lead label when peaks coincide.

To repeat the count analysis and republish the explorer with the current
illustrated inputs, use fresh IDs from the project root.

```sh
python -B script/analysis/case_studies/case_matrix.py gtex_case_matrix_65958480_02
python -B script/plot/analysis/gtex_case_matrix.py gtex_case_matrix_65958480_02 gtex_case_matrix_65958480_03
node script/plot/analysis/test_gtex_case_matrix.cjs
```

The refresh driver passes the current suffix to the matrix driver. Standalone calls default to revision 03 via `FIRST` and `EXT`.
The original illustrated run is `gtex_cases_visual_66127123_02` and the
extension uses `gtex_case_extensions_66127123_01`. For new runs use the refresh driver above to keep the previews and PDF in sync.

## Visually screened examples

The [illustrated report](../../../html_reports/cases/visual_cases.pdf) and its
[source manifest](../../../plot/analysis/gtex_cases_visual_66173564_04/manifest.csv)
use the primary NPMLE scan. The [five-page selection](../../../html_reports/cases/selected_cases.pdf)
repeats the first five pages of the full report. Pages 1–3 and 11–18
illustrate individual regions. Under both models the ZNF205 sets include
both leads, separated by 42,327 bp. The two candidate rankings change.
TSKS in skin has the largest absolute called CS posterior mean among the
67 one-to-two comparisons after requiring untied high-purity leads under
both models, no observed zeros, no Slider CS duplication overlap and
at least five observations per genotype at both Slider leads. All five
regions with a called |δ| > 0.5 have an empty two-copy group at one lead.
Both priors identify the same two TSKS SNPs. The close-up locates the CS
leads without assigning an additive PIP to the extra SNP. The seven other
tissues are the intersection of SuSiE and Slider high-purity lead records
for that SNP in each prior's `agreement_all_cs_tss_leads.csv`. A shared
lead does not require a δ call. This comparison cannot establish why the
extra set appeared.
APIP changes the candidate list, although both Slider lead PIPs are low.
MYLK4 and YBEY retain the lead of an originally low-purity set. SLC37A3
in colon has no additive set at any purity. Its six minor-allele homozygotes
and purity of 0.519 warrant caution. The unimodal run reports no set. DNase annotations use the pooled GRCh38 peaks and the four-model CS scores. They cannot establish tissue-specific
activity. The annotation mass is the component's posterior mass on annotated
SNPs, separate from the binary annotation of a single lead.

Pages 4–10 each show one oriented SNP across tissues together with
all of its estimable high-purity member records, including lfsr ≥ 0.05.
These are conditional SNP posterior means and discrete equal-tailed 95%
intervals. The phenotype panels highlight selected tissues with a common
lead across methods. The tissues can share donors. The (1 + δ)/2 ruler shows
the fraction of the fitted two-copy change reached by one copy, computed
from posterior mean δ. The diamonds show the observed group means.

The [paired SNP profiles](../../../plot/analysis/gtex_cases_visual_66173564_04/shared_snp_profiles.csv)
match gene, SNP with counted allele, tissue and genotype counts between
the NPMLE and unimodal high-purity member tables. All 124 records have
estimable δ under both priors. Unprefixed columns refer to NPMLE.
Each shared panel includes every such tissue, including noncalls.
The repeated MDGA1 esophageal panel shows just its positive lead on
page 9 and both leads on page 11. Both CSs meet lfsr < 0.05 under both
priors. The two β slopes differ in sign. Both displayed heterozygote
means lie above their respective midpoints.

The 34 distinct gene–tissue displays require no observed zero counts, unique Slider
leads, no Slider CS member overlapping a segmental duplication and at least
one CS call. The original PDF vector marks are redrawn on common axes.
For each method the track needs over 1,000 background markers and a maximum
gap below 5.3% of the regional span. At most four observations can have
the same printed height on an expression page. This is a display diagnostic,
not a raw phenotype test. The builder checks the coordinate transforms
against the printed axes, genotype counts, mean markers and exact lead PIPs.
It keeps the original box hinges, whiskers and jitter. Expression limits
are identical across all pages. PIP limits are identical within each region.
Only numerical tables supply reported statistics. No individual-level
records are exported to CSV.

Page 19 compares the two lead candidates directly under each model.
The [PIP table](../../../plot/analysis/gtex_cases_visual_66173564_04/pip_comparisons.csv)
uses `aa` and `ab` for SuSiE 1.0 PIPs at the additive and Slider leads,
and `sa` and `sb` for Slider PIPs at the same two SNPs. The additive values
come from the additive column in the MIX iteration 18 SNP export.
Absent entries are never treated as zero. CBS and FBLL1 in lung appear
only in this numerical contrast because the original displays failed the
regional density or expression criteria. The full explorer searches
remain independent of the display screen.

## Broader searches and earlier examples

The [large-effect review](../../../html_reports/cases/index.html#large)
includes [12 expression plots](../../../html_reports/cases/large_delta.pdf)
and [nine cross-tissue profiles](../../../html_reports/cases/shared_examples.pdf).
The archived profile books are under
`slider_fit_npmle_unimod/summaries/{npmle,unimodal}/vs_susie1.0/plot/multi_tissue_slider/tissue_profiles.pdf`.
Use the PDF viewer page number in the extracts. Printed numbers refer to
the original volumes. The large-effect CSV uses CS lfsr below 0.05 and
absolute posterior mean CS δ above 0.5 for both priors. Its 211 NPMLE
sets represent 205 gene–tissue pairs. The cross-tissue magnitude filter
instead applies to the same oriented SNP in one or more called tissues.
When the prior filter is enabled, one of those tissues must also pass
the donor and prior preferences. It does not restrict the table totals.

The [earlier shortlist](../../../html_reports/cases/shortlist.pdf) uses n ≥ 300 and NPMLE prior mass below 5% at |δ| > 0.3 as descriptive preferences. Only colon and esophagus qualify. We also considered other large tissues in the visually screened review. The multi-signal plots subtract contributions of other distinct Slider leads from normalized expression. They do not adjust for every SNP in the region. The report can overlay a line through the original orange homozygote mean markers with a circle at their midpoint. Their vector positions are used only for display. The original PDFs preserve the source plots and labels.

## Additional sets, recessive examples and TSKS across tissues

Open [the extension](../../../html_reports/cases/extensions.html) or the
[22-page PDF](../../../html_reports/cases/case_extensions.pdf). The original
shortlist is unchanged. Pages 1–2 compare the two TSKS leads across 27
tissues, showing all ten where at least one leads a retained set. Pages 3–6
compare recessive patterns, pages 7–9 cover prioritization and sharing,
pages 10–15 examine separation of signals, and pages 16–18 illustrate
gains of two sets. Pages 19–22 cover TUBB2A, KIAA0930, ZGRF1 and HLA-DOB
at equal set counts. Each comparison uses common scales for adjacent panels.
The individual points come from the archived plots. The count of points at
the same printed height in `pages.csv` flags visible ties at plot precision.
It cannot distinguish exact equality from values that round to the same height.

The extension uses the original `gtex_cases_65958480_01` summary and
`gtex_cases_visual_65958480_05` panel index. Run
`gtex_case_extensions_65958480_02` has [input hashes](../../../summary/analysis/gtex_case_extensions_65958480_02/inputs.csv),
[plot sources](../../../plot/analysis/gtex_case_extensions_66173564_04/pages.csv)
and [output hashes](../../../plot/analysis/gtex_case_extensions_66173564_04/manifest.csv).
Build a fresh version from the project root with the same local dependencies
as the original explorer.

```sh
python -B script/analysis/case_studies/case_evidence.py gtex_case_extensions_65958480_04
python -B script/plot/analysis/gtex_case_extensions.py gtex_case_extensions_65958480_04 gtex_case_extensions_65958480_04
node script/plot/analysis/test_gtex_case_extensions.cjs
Rscript --vanilla script/analysis/case_studies/lbf/test_export.R
```

The region table covers 2,439 gene–tissue comparisons including additional
examples and TSKS controls. The interactive screen contains the 2,279 with
a net increase in high-purity sets (minimum absolute correlation > 0.50)
from SuSiE 1.0 to Slider NPMLE. `multi_gain.csv` contains all 202 regions
with at least two extra sets. The lead gap is the minimum separation within
Slider. A set with no overlap shares no SNP with any reported additive set,
including low-purity sets. A call requires CS δ lfsr < 0.05. The magnitude
filter requires |posterior mean lead δ| > 0.42 in that same set. The called
set may be the shared set. Both two-copy counts and lead separations apply
to all retained Slider sets in a region. Only the SNP lfsr is used for the
TSKS cross-tissue lead comparison. Tissues can share donors.

The two evidence measures answer different questions.

* The conditional component log BF uses a uniform prior on tested SNPs.
  For 936 of 9,087 component records we could reconstruct it from the archived
  `94cfcce881b98d68571164dbf11a29c1` colocalization run. We used
  `log(H1) − log(H0) − log(p1) − log(f) − log(M)` with p1 = 0.0001,
  retained eQTL BF fraction f and the full eQTL SNP count M. We required
  valid records, positive probabilities safely above underflow and agreement
  across repeated estimates. This measures evidence for association conditional
  on the other fitted components. It does not test δ. Blanks mean unavailable.
* D is twice the difference in expected log likelihood for Slider versus
  additive SuSiE, computed from the final ELBO plus the sum of the KL terms
  in each fit. The audit checks the full SNP intersection and sample counts.
  Donor identities could not be matched for these 2,439 comparisons.
  See `sample_check`. The region score has no
  calibrated likelihood-ratio p-value. Selection on extra sets limits its
  interpretation.

The plot driver also creates `case_lbf.zip`. To repeat job 66127123, upload it to the RCC project
root to extract native component and lead SNP log BFs for 419 targeted
gene–tissue pairs (285 genes). The PWP2 thyroid record lacks an additive
fit and is excluded from paired comparisons. Keep the results separate
from the reconstructed values. See [the export guide](lbf/README.md) for
verification and output fields.

```sh
cd /project2/mstephens/wdenault/susie_mix
unzip -n case_lbf.zip
sha256sum --quiet -c case_lbf/SHA256SUMS && sbatch case_lbf/run.sh
```

## Additional sets and evidence for non-additivity

The [gallery](../../../html_reports/cases/gains.html) opens at NMRK1 in nerve.
Pages 2–4 cover L1TD1. Pages 5–6 show a segmental duplication at LGALS7
and the matched SuSiE 1.0 refit for KANK3 in testis. The refit contributes to none of the original count comparisons.
Pages 7–9 show NMRK1, PIGZ and GSTM3. Page 10 follows the NMRK1 lead
across tissues. The graphics use archived GTEx plots for expression marks and numerical exports for counts, coordinates and evidence. KANK3 also uses the matched PIP export. For the other pairs the exports allow verification of sample counts only. LGALS7 in salivary gland has saved values.
Where only an earlier reconstruction is available, a dagger marks that estimate.

* The [census](../../../summary/analysis/gtex_gain_examples_65958480_01/census.csv)
  counts gene–tissue pairs for which the number of sets at min |r| > 0.50
  increased relative to SuSiE 1.0. Gross extra sets sum the positive count
  differences. For NPMLE the gross difference was 2,491 and the net was 1,980
  after 511 losses. Calls use CS-level δ lfsr in any retained set. The census
  distinguishes calls in one-to-one matched and unmatched sets.
* In 2,059 of the 2,279 NPMLE pairs with an increase, no retained set
  passed 0.05. Of those, 1,072 had zero recorded forced mass in every
  retained set, 492 had mass one throughout, and 495 fell between these
  extremes. Forced mass is the fraction of a set's component weight
  assigned to variants with δ fixed at zero. This classification says
  nothing about variants outside the set or the cause of the increase.
* The [recurrence check](../../../summary/analysis/gtex_gain_recurrence_65958480_01/disjoint_leads.csv)
  tests exact variant membership against all additive sets at any purity
  in the same pair. For disjoint Slider sets it looks up the same lead,
  counted allele and gene among high-purity additive sets in other tissues.
  The [one-to-two subset](../../../html_reports/cases/one_to_two.csv)
  requires no call at 0.05, no forced weight, one high-purity additive set,
  two high-purity Slider sets and exactly one disjoint Slider set.
  All 47 NPMLE and 50 unimodal cases link to the original plots in the gallery.
  Tissues can share donors. This is a descriptive screen without an independent
  replication cohort. The results do not quantify power.

The [figure manifest](../../../plot/analysis/gtex_gain_examples_65958480_01/manifest.csv)
records the inputs and published files. The summary runs are
`gtex_gain_examples_65958480_01` and `gtex_gain_recurrence_65958480_01`.
To rebuild under new IDs from the repository root, run

```sh
python -B script/analysis/case_studies/gain_examples.py gtex_gain_examples_65958480_02
python -B script/analysis/case_studies/gain_recurrence.py gtex_gain_examples_65958480_02 gtex_gain_recurrence_65958480_02
python -B script/plot/analysis/gtex_gain_examples.py gtex_gain_examples_65958480_02 gtex_gain_recurrence_65958480_02 gtex_gain_examples_65958480_02
node script/plot/analysis/test_gtex_gain_examples.cjs
```

The plot command also publishes `case_lbf_plus.zip` at the project root.
It uses the [same read-only extractor](lbf/README.md) for 12 gene–tissue
pairs absent from the first 419. LGALS7 in salivary gland was already in
the first job. Only the Slider estimates for KANK3 are in this earlier extraction. The separate review ZIP supplies the additive refit. Upload the
supplementary archive to the RCC project root and run

```sh
cd /project2/mstephens/wdenault/susie_mix
unzip -n case_lbf_plus.zip
sha256sum --quiet -c case_lbf_plus/SHA256SUMS && sbatch case_lbf_plus/run.sh
```

The new job uses its own Slurm ID for `summary/analysis/case_lbf_<job_id>/`.
Check the COMPLETE marker before transferring the directory.

## Rebuild locally

Run from the project root with R and data.table, Python 3.11+ with pypdf and reportlab, Arial or DejaVu Sans, Poppler pdftoppm and Node.js. The archived summary files and original PDF volumes are required. No new fits or cluster jobs are needed. Use fresh IDs for new summary and visual runs. To rebuild just the current HTML, use the final Python plot command with `gtex_cases_65958480_01 gtex_leads_65958480_01 gtex_cases_visual_66127123_02`.

```sh
Rscript --vanilla script/analysis/case_studies/gtex_case_review.R gtex_cases_65958480_02
python script/plot/analysis/gtex_case_pdfs.py gtex_cases_65958480_02
python -B script/plot/analysis/gtex_large_delta_pdfs.py gtex_cases_65958480_02
python -B script/analysis/case_studies/lead_distances.py gtex_cases_65958480_02 gtex_leads_65958480_02
python -B script/plot/analysis/gtex_visual_cases.py gtex_cases_65958480_02 gtex_leads_65958480_02 gtex_cases_visual_65958480_07
python -B script/plot/analysis/gtex_case_review.py gtex_cases_65958480_02 gtex_leads_65958480_02 gtex_cases_visual_65958480_07
node script/plot/analysis/test_gtex_case_review.cjs
python script/maintenance/collect_html_reports.py
python script/maintenance/collect_html_reports.py --check
```

The R script verifies member eligibility, source audit totals, per-case counts and the segmental duplication sensitivity subset. The PDF builder checks the gene, tissue, sample size, prior and every Slider lead against the original plot. The HTML builder uses the current shortlist PDF. The Node test exercises the table filters, checks static paths and renders every data row. The catalogue copies the finished reports and associated assets and records SHA-256 values in `html_reports/manifest.csv`. The case explorer has its own generator. Keep all case files local.
