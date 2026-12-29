# GTEx fine-mapping with SuSiE, SuSiE-MIX and Slider

Start here for the paper, the cluster jobs and the analysis archive. Work from the original `susie_mix` root. The [scan registry](results/README.md) identifies the fitted objects and the [EM guide](script/maintenance/EM_HISTORY.md) records which rounds and initializations are needed to reproduce them.

## Genome-wide TSKS experiment

Upload the [Midway ZIP](primary_gw_01.zip) to the project root. Follow the [protocol and commands](script/analysis/credible_sets/primary_gw_01/README.md) for the nine-pair pilot, then the census. The [paired scan](summary/analysis/primary_gw_frame_01/README.md) identifies 20,477 gene–tissue pairs with exactly one retained additive SuSiE CS. Of these, 350 originally had multiple NPMLE Slider sets. This screen alone cannot attribute any gain to primary SNP coding. The census tests whether the same secondary CS appears when only the primary SNP is freed and disappears when only that SNP is constrained. Pairs with multiple additive CSs are reported separately. See [release 01](summary/analysis/primary_gw_release_01/README.md) for provenance and local checks.

## GTEx manuscript review

The [current GTEx manuscript](output/figure_manuscript/figures/slider_gt_cases_08/Slider_GTEx.pdf) has taller expression plots in Figure 5 and Supplementary Figure S50b. [Inspect the two pages](output/figure_manuscript/figures/slider_gt_cases_08/Figures_5_and_S50.pdf), [review all eight examples](output/figure_manuscript/figures/slider_gt_cases_08/GTEx_revised_figures.pdf), [redraw the 56 figures in R](output/figure_manuscript/figures/slider_gt_cases_08/Reproduce/README.md) or use the [portable kit](output/figure_manuscript/figures/slider_gt_cases_08/Slider_figures_collaborator.zip) with the authorized export from Midway job 66323625. [Release 08](output/figure_manuscript/figures/slider_gt_cases_08/README.md) preserves the original observations and analysis. The [case study audit](output/figure_manuscript/figures/slider_gt_cases_07/Case_review.md) accompanies [release 07](output/figure_manuscript/figures/slider_gt_cases_07/README.md).

The previous [release 06](output/figure_manuscript/figures/slider_gt_cases_06/README.md) introduced the direct Midway export. [Release 05](output/figure_manuscript/figures/slider_gt_cases_05/README.md) used archived display coordinates.

A completed version 04 Midway export works with the new scripts. See the [24 GiB recovery and progress instructions](summary/analysis/case_retry_66322685_01/README.md) for the archived version 04 launcher. For a fresh extraction use [case_inputs_05.zip](case_inputs_05.zip) and its [Midway instructions](script/analysis/case_studies/case_inputs_05/README.md). Keep the returned tables within the authorized GTEx workspace.

The [archived release 04](output/figure_manuscript/figures/slider_gt_cases_04/Slider_GTEx.pdf) has four main examples (Figures 3–6) and seven supplementary examples (S47–S53). [Review the eleven case pages](output/figure_manuscript/figures/slider_gt_cases_04/GTEx_revised_figures.pdf), [redraw all 59 figures locally](output/figure_manuscript/figures/slider_gt_cases_04/Reproduce/README.md) or use the [collaborator ZIP](output/figure_manuscript/figures/slider_gt_cases_04/Slider_figures_collaborator.zip) with aggregate boxes. The [release notes](output/figure_manuscript/figures/slider_gt_cases_04/README.md) cover the wider genomic views, the platelet-count analysis and the origin of the plotted observations.

The [archived release 03](output/figure_manuscript/figures/slider_gt_cases_03/Slider_GTEx.pdf) includes ITGAD, TSKS, CYP4F11 and TPSD1 as Figures 3–6 and eight further cases in Figures S47–S54. [Review the changed pages](output/figure_manuscript/figures/slider_gt_cases_03/GTEx_revised_figures.pdf), [redraw all 60 figures locally](output/figure_manuscript/figures/slider_gt_cases_03/Reproduce/README.md) or use the [collaborator archive](output/figure_manuscript/figures/slider_gt_cases_03/Slider_figures_collaborator.zip) with aggregate boxes. The [release notes](output/figure_manuscript/figures/slider_gt_cases_03/README.md) distinguish local display coordinates from the [Midway original-data export](script/analysis/case_studies/case_inputs/README.md).

The [previous GTEx manuscript](output/figure_manuscript/figures/slider_gt_cases_02/Slider_GTEx.pdf) presents ITGAD, TSKS and CYP4F11 as Figures 3–5. Its [source and validation notes](output/figure_manuscript/figures/slider_gt_cases_02/README.md) and [plot driver](script/plot/analysis/manuscript_panels.R) remain available.

The [completed CYP4F11 and TSKS stability analysis](summary/analysis/cyp_tsks_66277124_01/review.md) for Midway job 66277124 compares primary and secondary constraints under both priors. In TSKS skin, the second singleton depends on primary coding. In CYP4F11, the main effect is improved secondary localization, with additional sensitivity to the standalone SuSiE variance rule in adrenal gland. See the [figures](plot/analysis/cyp_tsks_66277124_01/CYP4F11_TSKS.pdf), [portable R archive](plot/analysis/cyp_tsks_66277124_01/CYP4F11_TSKS_R.zip), [paired comparisons](summary/analysis/cyp_tsks_66277124_01/contrasts.csv) and [proposed manuscript paragraphs](summary/analysis/cyp_tsks_66277124_01/manuscript.md). The [case analysis script](script/analysis/case_studies/cyp_stability_cases.py) and [R driver](script/plot/analysis/cyp_tsks_stability.R) use the same numeric suffix as the review script below.

The [stability review script](script/analysis/case_studies/cyp_stability_review.py) reads a completed job archive under `summary/analysis/cyp_stability_v2_JOBID/review.zip` without extracting it. Run `python -B script/analysis/case_studies/cyp_stability_review.py 66277124 01` for job 66277124, using a fresh numeric suffix for reruns. It checks the release fingerprints and archived fits, compares the 46 Slider pairs by CS members, leads and PIPs, and reports the 12 standalone SuSiE fits separately.

Use the [combined stability package](summary/analysis/cyp_stability_v2_66213724_66197922_01/README.md) to run extended CYP4F11 thyroid, CYP4F11 adrenal gland and TSKS skin refits as one Midway job. The [launcher and study design](script/analysis/case_studies/cyp_stability_v2/README.md) explain the original replays and extended controls. The [thyroid subsampling audit](summary/analysis/primary_subsample_review_66197944_01/review.md) separates recovery of the two specific leads from observing any two CSs in paired subsets of 115 and 141 donors.

The [CYP4F11 constrained refits](summary/analysis/cyp27_review_66213724_01/review.md) compare the full and additive-primary models in 27 groups. Both thyroid and adrenal gland retain the secondary lead with wider sets. The linked-SNP and all-additive controls distinguish the two tissues. See the [paired figure](plot/analysis/cyp27_review_66213724_01/CYP4F11.pdf), [portable R kit](plot/analysis/cyp27_review_66213724_01/CYP4F11_R.zip), [audit and table generator](script/analysis/case_studies/cyp27/review.py) and [optional longer RCC check](summary/analysis/cyp_stability_66213724_01/README.md).

The [CYP4F11 tissue comparison](summary/analysis/cyp_context_65958480_01/review.md) follows the two thyroid secondary variants, the full adrenal CS and their additive counterparts across all 27 groups. The [comparison script](script/analysis/case_studies/cyp_context.py) uses archived fit summaries. For the separate within-Slider experiment, the [RCC bundle](summary/analysis/cyp27_bundle_65958480_01/cyp27_v1.zip) fixes only rs12985091 in each tissue and tests possible substitution by linked SNPs. See the [instructions and interpretation](script/analysis/case_studies/cyp27/README.md) and [release checks](summary/analysis/cyp27_bundle_65958480_01/README.md). A separate two-tissue archive is written before processing the other groups. The constrained comparison requires the frozen genotype and expression inputs on RCC.

The [earlier case-study manuscript](output/figure_manuscript/figures/slider_gt_cases_01/Slider_GTEx.pdf) used CYP4F11, TPSD1 and ITGAD in Figure 3. Its [release and checks](output/figure_manuscript/figures/slider_gt_cases_01/README.md), [standalone CYP4F11 R plot](output/figure_manuscript/figures/slider_gt_cases_01/R/CYP4F11.R) and [figure driver](script/figure_manuscript/25_case_loci.R) remain available.

The [27-tissue CYP4F11 analysis](summary/analysis/cyp_manu_65958480_01/provenance.md) and [five-gene comparison](summary/analysis/manuscript_candidates_65958480_01/review.md) use the existing paired scan. Reproduce them with [cyp_manu.py](script/analysis/case_studies/cyp_manu.py) and [manuscript_candidates.py](script/analysis/case_studies/manuscript_candidates.py). The [ITGAD source notes](summary/analysis/itg_public_65958480_01/provenance.md) separate the published lead match from formal colocalization.

### Previous DNase analysis

The [updated manuscript](output/figure_manuscript/figures/slider_gt_dnase_01/Slider_GTEx.pdf) reports the paired posterior shift on pooled DNase clusters and the unadjusted tissue-matched lead check on pages 8, 11, 29 and 39. The [release record](output/figure_manuscript/figures/slider_gt_dnase_01/README.md) links the inputs and checksums. The [RCC workflow](script/analysis/credible_sets/tissue_dnase/README.md) compares posterior mass and lead overlap after adjustment for TSS distance and SNP MAF, for both Slider priors with and without segmental duplications. Use `tissue_dnase.zip` and `bash tissue_dnase/run.sh submit` after extraction. These adjusted estimates require the saved fits on RCC.

### Earlier GTEx snapshot

[Read the GTEx results and figures](output/figure_manuscript/figures/slider_gt_66106005_01/GTEx_review.pdf)
or [open the full manuscript](output/figure_manuscript/figures/slider_gt_66106005_01/Slider_GTEx.pdf).
This snapshot uses reports 65958473 and 65958480 with SNP-collapsed SuSiE-MIX
at iteration 18. It separates CS counts from simulation power, new and
additional sets from matched sets, and lead-SNP calls from CS-level evidence.
The [figure instructions](script/figure_manuscript/README.md) describe how to
regenerate Figure 2 and S35–S47, including the three existing GWAS traits.
A source and figure checksum manifest accompanies the PDFs. S35d shows
donor counts and marks the 5% reference with a regular bottom tick labelled 5.
The revised abstract, Results, Discussion and appendices report within-gene
sign agreement across tissues. [Figure 2g](output/figure_manuscript/gtex.pdf)
shows all 11 NPMLE gene–lead pairs with calls in at least ten tissues.
[Figure S42a–d](output/figure_manuscript/figures/delta_distribution.pdf)
excludes CSs with all mass fixed at zero, retaining partially estimable sets. [S40](output/figure_manuscript/figures/lead_direction.pdf) now uses
25,588 NPMLE leads from RCC job 66106005. The [reproduction guide](script/figure_manuscript/README_s40.md)
covers the scatterplot, sign counts and genotype and expression sensitivity checks.

## HTML reports and case studies

[ITGAD, platelet count and SNP priority](plot/analysis/itg_review_65958480_03/ITGAD_and_SNP_priority.pdf) follows rs8050500 through 27 project groups and the public GTEx tissues. Existing literature and Open Targets already connect this liver eQTL to platelet count. The review also compares MDGA1 across tissues, the TPSD1 and FAM118A lead changes and all paired singleton sets. See the [evidence and reproduction guide](script/analysis/case_studies/ITGAD.md) and [public sources](summary/analysis/itg_public_65958480_01/provenance.md).

[Fifteen GTEx case studies](plot/analysis/gtex_portfolio_65958480_02/GTEx_cases.pdf) compares the evidence for each example with its main limitation. The [case index](plot/analysis/gtex_portfolio_65958480_02/case_index.csv) links the pages to the [full screen](summary/analysis/gtex_critical_65958480_01/audit.csv). The review covers all 1,307 NPMLE CS calls with a comparable additive fit. It includes three cross-tissue profiles, the ITGAD platelet-count comparison, matched lead switches and earlier candidates held in reserve. See the [reproduction guide](script/analysis/case_studies/PORTFOLIO.md) for denominators, visual checks and the optional export of missing log Bayes factors.

[When the lead SNP changes](html_reports/gtex/lead_dnase/index.html) compares paired DNase overlap and distance to the transcription start site. The [CYP4F11 review](html_reports/gtex/lead_dnase/CYP4F11.pdf) shows exact CS membership in three tissues, the recurrent lead in 20 tissues and the three regional plots. [Reproduction and definitions](script/analysis/case_studies/README_gtex_case_review.md#changed-leads-and-cyp4f11) describe the scope of both analyses.

[CYP4F11 across 27 tissues](html_reports/gtex/lead_dnase/CYP4F11_concordance_01.html) compares the shared primary lead and the two thyroid secondary SNPs under both priors. [The tables and provenance](summary/analysis/cyp4f11_concordance_65958480_01/provenance.md) describe the archived results. To reproduce with a fresh numeric suffix, run `python script/analysis/case_studies/cyp4f11_concordance.py 02` followed by `python script/plot/analysis/cyp4f11_concordance.py 02`.

[The RCC constrained refits](script/analysis/case_studies/primary_refit/README.md) test whether allowing non-additivity at the primary set changes recovery of a separate secondary set in CYP4F11, TSKS and KANK3. The [bundle](primary_refit.zip) includes a separate paired thyroid subsampling experiment. Both jobs generate versioned aggregate reports in `summary/analysis`.

[Four manuscript examples](html_reports/cases/four_cases.pdf) illustrate a recessive-like association in CKS1B, a shift in SNP priority in ZNF205, a second singleton in TSKS and a shared departure from additivity in MDGA1.

[Browse all 46 illustrations](html_reports/cases/shortlist.html), [open the casebook](html_reports/cases/shortlisted_cases.pdf),
[view KANK3 in testis](html_reports/cases/KANK3_testis.pdf) or [compare L1TD1 across tissues](html_reports/cases/L1TD1.pdf).
The [lookup](html_reports/cases/shortlist.html#lookup) distinguishes component and lead natural log Bayes factors for association.
The [KANK3 and L1TD1 comparison](html_reports/cases/shortlist.html#focal) aligns the 15 shared Slider leads
with their CS lfsrs and both conditional LBFs for each prior. Asterisks mark different membership across priors.
The [comparison CSV](html_reports/cases/KANK3_L1TD1.csv) retains unrounded estimates, lead ties and fixed mass.
The validated export from RCC job 66173564 adds 61 components from 12 pairs to the 1,951 components from job 66127123.
Together, 416 of 431 targeted pairs have reported sets. Each prior has 429 comparable original regional fits.
The targeted [KANK3 refit](html_reports/cases/KANK3_testis.pdf#page=2) adds one additive component to the lookup (2,013 in total) and one comparison per prior labelled `matched_refit`. The [five L2 candidates](html_reports/cases/KANK3_L2_pips.csv) have PIPs from all three fits.
The [breast comparison](html_reports/cases/L1TD1.pdf#page=3) tracks the four members of L1TD1 L3 across seven tissues.
The [case workflow](script/analysis/case_studies/README_gtex_case_review.md) documents the single-command update and checks.
The current casebook uses 13 common columns on its 38 regional pages. The cross-tissue panels run from largest to smallest absolute NPMLE lead δ.
2ΔELL describes the regional change in expected log likelihood. The component LBF uses all candidate SNPs, including those outside the credible set.

The [additive error record](enrichment/comparison/mix18_segdup/e1997c7d83caa2c6e82a0fcef191cbf6/tables/gene_eligibility.csv) excludes KANK3 across tissues.
The [one-fit RCC bundle](kank3_additive.zip) recorded PLINK exit 127 and refitted testis only. Job 66191108 matched all 211 donors and 2,491 SNPs. Follow the [job instructions](script/analysis/case_studies/kank3_additive/README.md).
Keep this sensitivity analysis separate from the original scan denominators.
The [Figure 3 script](script/figure_manuscript/24_gtex_cases.R) uses the verified first export and checks regional denominators.
The [draft snapshot](output/figure_manuscript/figures/slider_gt_66173564_01/GTEx_review.pdf) includes the GTEx results, methods and supplement.

[Explore the CS heatmap](html_reports/cases/matrix.html) for all 398,256 comparable
gene–tissue pairs, with a searchable table for the 23,936 with at least one set.
The [five illustrated cases](html_reports/cases/five_cases.pdf) are CKS1B, ZNF205,
TSKS, MDGA1 and TEKT3. Matched sets share colours between the PIP tracks.
Red and blue SNP centres indicate positive and negative δ at SNP lfsr < 0.05.

The [extra-set gallery](html_reports/cases/gains.html) and its
[10-page PDF](html_reports/cases/gain_examples.pdf) compare L1TD1 in three
tissues, LGALS7, KANK3, NMRK1, PIGZ and GSTM3. Page 10 follows the extra
NMRK1 nerve lead across tissues. The [filtered case table](html_reports/cases/gains.html#details)
links 47 NPMLE and 50 unimodal one-to-two comparisons to their archived
plots. These counts describe selected GTEx fits. The [supplementary RCC export](case_lbf_plus.zip)
reads 12 further gene–tissue pairs from the saved fits.

[Browse the reports](html_reports/index.html) or open the
[original five cases](html_reports/cases/selected_cases.pdf) for SLC37A3,
ZNF205, TSKS, ERAP2 and RGS11. In the [full report](html_reports/cases/visual_cases.pdf),
pages 4–10 show seven shared SNPs. Pages 9 and 11 follow MDGA1 across
tissues and then compare its two calls in esophagus. Pages 12–18 show
additional loci and page 19 follows the same SNPs under both models.
The [paired prior comparison](html_reports/cases/index.html#sensitivity)
uses 124 tissue records. The [lead distances](summary/analysis/gtex_leads_65958480_01/lead_distances.csv)
distinguish a shift in a matched lead from the distance to an additional
lead. The [panel sources](plot/analysis/gtex_cases_visual_66173564_04/panels.csv)
give the original page references, lead positions and pooled DNase scores.
Also see
[12 examples with large slider estimates](html_reports/cases/large_delta.pdf)
and [nine cross-tissue profiles](html_reports/cases/shared_examples.pdf).
The [case explorer](html_reports/cases/index.html) separates
[multiple significant CSs within a tissue](html_reports/cases/index.html#multiple)
from [the same gene and SNP across tissues](html_reports/cases/index.html#shared).
The [extended comparison](html_reports/cases/extensions.html) follows both
TSKS leads across tissues and filters all 2,279 regions with more high-purity
sets under Slider NPMLE by lead separation, genotype count and evidence for δ.
The [22-page PDF](html_reports/cases/case_extensions.pdf) includes CKS1B,
MDGA1, examples with two extra sets and four equal-count comparisons on
pages 19–22. The [RCC export](case_lbf.zip)
reads conditional log Bayes factors directly from saved fits.
The [case review guide](script/analysis/case_studies/README_gtex_case_review.md)
documents the denominators, inputs and rebuild commands. The collection
keeps the original report paths intact. Run
`python script/maintenance/collect_html_reports.py --check` to verify the copies.

## Project map

| Directory | Contents |
|---|---|
| `results/<model>/` | Original and final scan locations. Original additive files remain directly under `results/`. The six model labels are in the scan registry. |
| `archive/em/` | EM attempts, metadata, history, jobs and recovery material. Keep the original runs, including warm starts, in place. |
| `archive/bundles/`, `archive/scripts/` | Historical releases, maintenance scripts and superseded scan variants. |
| `simulation/<study>/` | Simulation output. Each run keeps its plan, settings, QC, seeds, timing, logs, checkpoints and truth together. |
| `summary/<model>/` | Reduced tables and analysis outputs. `summary/analysis` holds cross-model diagnostics. `summary/simulation` holds simulation tables. |
| `enrichment/<model>/<type>/` | Per-model conservation, functional and colocalization outputs. Shared full runs remain together under `enrichment/comparison`. |
| `plot/` | Rendered figures organized under simulation, analysis, summary, enrichment and manuscript. |
| `script/scan/` | SuSiE 1.0, MIX, Slider EM and the fixed-prior workflow. The last separates bootstrap, prior learning and fitting. |
| `script/simulation/` | Main study, n250, small delta, sign, MAF, initialization and prior recovery studies. |
| `script/generate_summary/`, `script/enrichment/` | Post-fit summaries and enrichment routines. |
| `script/analysis/` | Credible sets, expression, direction and MAF, diagnostics, case studies, colocalization and model-specific work. |
| `script/plot/` | Figure drivers in `simulation`, `analysis`, `enrichment`, `coloc` and `manuscript`. Put reusable drawing functions in `functions`. Preserve the established manuscript sources in `script/figure_manuscript`. |
| `script/draft/` | Scratch work and historical brouillons. Keep production pipelines independent of these files. |
| `job/` | [Submission guide](job/README.md). The EM tree retains separate launch environments for historical attempts. |
| `inventory/`, `script/maintenance/` | Private, dated reports plus the tools to recreate the layout and preserve provenance. |
| `data/`, `recovery/` | Inputs, gene lists and recovery environments. Retain versioned dependencies alongside their manifests. |

## Collapsed MIX 018 and Slider in GTEx

Open the [interactive four-model review](plot/analysis/mix18_65958480_v3/index.html) for CS counts by tissue and purity, signed posterior means of δ, MIX coding mass, enrichment and searchable disease colocalizations. The [tables](summary/analysis/mix18_65958480_v3) and [input manifest](summary/analysis/mix18_65958480_v3/input_manifest.csv) correspond to completed RCC reports 65958473 and 65958480. Keep the transfer archive and outputs local.

The [analysis](script/analysis/susie_mix/mix18_review.R) reads the recovered tables and the original `94cfcce881b98d68571164dbf11a29c1` follow-up. The broader screen reuses the latter's Slider results after checking the two additive exports, including all 23,794 high-purity additive CS–GWAS comparisons. [fixed_coloc.csv](summary/analysis/mix18_65958480_v3/fixed_coloc.csv) compares common components and includes H4 recomputed on clean SNPs. [screen_detail.csv](summary/analysis/mix18_65958480_v3/screen_detail.csv) uses each model's own assessable sets and original H4, optionally removing entire CSs that intersect segmental duplications. The broader comparison tracks shared and discordant hits per gene, tissue, trait and GWAS component in `screen_hits.csv` and `screen_changes.csv`. The unmasked gene explorer shows the highest available H4 per model when any model reaches 0.8.

The [histogram](plot/analysis/mix18_65958480_v3/index.html#delta) counts each high-purity CS once per prior, using the conditional CS posterior mean `cs_delta_mean`. Keep both `slider_fit_npmle_unimod/summaries/<prior>/vs_susie1.0/plot/slider_case_credible_sets.csv` files for verification of fixed zeros. This check covers all strictly new and additional sets and some other sets. [delta_summary.csv](summary/analysis/mix18_65958480_v3/delta_summary.csv) gives quantiles and threshold counts by group. Groups can overlap. `delta_hist.csv` contains the counts for 40 bins on [−1, 1] and filters for the offline HTML. Group assignments precede the duplication filter.

`origin.csv` includes all 398,256 regions and separates regions by the comparator's CS status. `coding.csv` uses the within-set sum of recessive and dominant shares above 50% as an exploratory descriptive threshold. `enrichment.csv` uses posterior mass minus local background in percentage points. `precursor_check.csv` compares the same signals directly, using one-to-one assignments to low-purity additive sets before masking. `called_difference.csv` adds tissue and tissue-by-exact-set-size sensitivity analyses with 1 Mb TSS block intervals. These are exploratory analyses of the same sample. Keep native purity and exhaustive dosage purity separate.

The archive `mix18_final_results.tar.gz` has SHA-256 `6e4970ebb8405fbc096ea855feb2281cef13645469725284f01d5a52d12c45ed`. It has already been extracted locally. For a fresh checkout extract at the project root, expand the segdup `review.zip` into its sibling `tables/` directory and expand the follow-up `review.zip` in its own directory. Verify the latter against `TABLE_SHA256SUMS`. Retain the original Slider agreement tables for both priors. The [report driver](script/plot/analysis/mix18_review.R) uses a UTF-8 R session with data.table and refuses existing destinations. Rebuild with a fresh ID.

```bash
Rscript --vanilla script/analysis/susie_mix/mix18_review.R mix18_65958480_v4
Rscript --vanilla --encoding=UTF-8 script/plot/analysis/mix18_review.R mix18_65958480_v4
```

## RCC update after the 22 December inventory

**25 December recovery for enrichment array 65717572.** The simulation completed with 224,000 fits. Use [the eligibility audit and recovery launcher](script/enrichment/mix18/recovery/README.md) in `mix18_recover.zip` for the enrichment and downstream analyses. It checks the original 100 chunks, creates a separate run key and requires the 398,256 archived pairs. Keep the initial deployment, logs and checkpoints unchanged.

For the submitted paired simulation and four-method GTEx study, the [read-only progress script](job/maintenance/check_progress.py) checks Slurm, saved checkpoints and reports, including the optional MIX follow-up. See the [monitoring instructions](job/RCC_STUDIES.md#monitoring-and-transfer).

For the RCC checkout with the navigation layout already applied, use [the staged physical cleanup guide](script/maintenance/physical/README.md) and `rcc_cleanup.zip`. Start with the preview. Keep deployed scans and their working paths in place for ongoing analyses. Do not rerun a layout installer after a physical move.

For the four-method analysis with and without segmental duplications, use [the updated enrichment guide](script/enrichment/mix18/SEG_DUP.md) and `rcc_update_segdup.zip`. Run `bash enrich_segdup/run.sh start` for enrichment alone. The combined release keeps the paired simulation unchanged. Its optional layout tools and joint launcher use `rcc_segdup/`. The archived three-method sensitivity results are in [the paired interval table](enrichment/comparison/mix18/segdup_local/gain_intervals.csv) and [the wider exclusion analysis](enrichment/comparison/mix18/segdup_window/cs_counts.csv).

Use [the RCC update guide](script/maintenance/RCC_UPDATE.md) for the project already inventoried. The combined `rcc_update.zip` adds a fast navigation plan, a private metadata snapshot, a separate historical archive job and two analyses. The [assessment](inventory/rcc_assessment/README.md) and [script exceptions](inventory/rcc_assessment/version_review.csv) are private local reports. The archived version of the main simulation uses the directory `simulation results` on RCC and `simulation_results` on this computer.

The updated matched simulation supersedes the earlier paired run for new analyses. The four-model enrichment report uses the existing verified annotation blocks together with a new SNP-level MIX summary. Use `enrich_mix18/run.sh` in that release for the four-model comparison and keep the two-model launcher for separate work.

## Expanded RCC enrichment and GWAS colocalization

The [offline UCSC chain installer](script/analysis/slider/gwas_chains/README.md) repairs the GRCh37 and GRCh36 liftOver cache for the deployed GWAS bundle. The local archive is `output/slider_gwas_chains_rcc_v1.zip`. Extract with `unzip -n` and run `bash job/enrichment/slider_gwas_chains.sh` in the Midway3 project. The installer verifies and registers both originals under `data/slider_enrichment_coloc/raw/chains/` using the existing engine's lock and receipt format. An active wave can keep running. Resume unfinished traits under their original run ID after the queue drains.

The [enrichment guide](script/analysis/slider/expanded_enrichment/README.md) and the [GWAS and coloc guide](script/analysis/slider/gwas_coloc/README.md) document two independent jobs for the existing Midway3 scan. Both use SuSiE Slider NPMLE versus SuSiE 1.0 as the primary comparison. Use a separate run identifier when adding the unimodal sensitivity. The local transfer release is `output/slider_expanded_rcc_20261228_01/` with one ZIP per job and a SHA-256 manifest. Keep the raw data and archives local.

- `slider_expanded_enrichment_rcc.zip` installs `job/enrichment/slider_expanded_enrichment.sh`. It uses the original annotation files plus Siraj MPRA, 25 ENCODE proxy datasets and five external eQTL Catalogue datasets. It produces a review ZIP with tables, an HTML index and the [primary enrichment PDF driver](script/plot/enrichment/slider_expanded.R) output.
- `slider_gwas_coloc_rcc.zip` installs `job/enrichment/slider_gwas_coloc.sh`. The default panel runs all 47 eligible GWAS in restartable batches, including the three starter traits. The [Pan-UK Biobank and FinnGen panels](script/analysis/slider/gwas_panels/README.md) have separate run IDs. The [report guide](script/analysis/slider/coloc_report/README.md) defines the conditional shared-SNP switch, supporting comparisons, denominators and prior sensitivity.

Extract each desired ZIP with `unzip -n` in the RCC project root. Check its hashes before submitting. Both use private copies of the original analysis engines and leave the starter scripts and launchers in place. To rebuild locally, run `python script/analysis/slider/build_expanded_bundles.py NEW_RELEASE_DIRECTORY` with the original compressed sources under `data/slider_enrichment_coloc/raw`. The builder checks for physical source files, writes fresh manifests and verifies both archives. Run the offline tests in a fresh extraction. Preserve the run plans, input receipts and job histories on RCC.

## Local Slider enrichment figures

From the project root, render the [enrichment report](script/analysis_slider_npmle_unimod/enrichment_report/README.md) from the transferred, verified run and use a fresh output directory for each rerun. The DNase figure needs the full matched-pair inputs when building the report so it can compare changed and unchanged leads.

```bash
Rscript --vanilla script/analysis_slider_npmle_unimod/enrichment_report/report.R slider_fit_npmle_unimod/summaries/followup/enrichment/8f79c76c10da0bff72ac3bb867abdb24 plot/enrichment/slider_8f79c76c_20261222_01
Rscript --vanilla script/plot/enrichment/slider_dnase.R plot/enrichment/slider_8f79c76c_20261222_01 plot/enrichment/slider_8f79c76c_20261222_01/dnase
```

Open `index.html` for the NPMLE and unimodal comparisons with SuSiE 1.0. The separate `dnase/slider_dnase.pdf` compares the primary NPMLE results before and after rematching sets with purity above 0.5. Panel A includes differences in which sets the models report. Panel B compares the full posterior within matched pairs. Lead subgroups exclude ties. The companion CSV retains the estimates, interval bounds, counts and locus counts for both scopes.

## Enrichment by slider sign and cross-tissue recurrence

The [analysis notes](script/analysis/slider/DELTA_ENRICHMENT.md) describe how to separate positive and negative CS-level calls and test SNPs present in high-purity CSs across tissues. The primary run uses the fixed NPMLE fit. The unimodal fit is a separate sensitivity analysis. See the [results](enrichment/comparison/delta_8f79c76c_20261222_01), [figures](plot/enrichment/delta_8f79c76c_20261222_01/delta_enrichment.pdf) and [revised Slider GTEx manuscript](plot/manuscript/slider_enrichment_20261222_01/Slider_GTEx.pdf). The report and the manuscript use the same verified GRCh38 annotations. No convergence exclusions are applied.

The [phastCons sensitivity analysis](script/analysis/slider/DELTA_ENRICHMENT.md#conservation-at-two-lfsr-thresholds) compares negative and positive delta at lfsr below 0.05 and 0.10. The [plot](plot/enrichment/conservation_8f79c76c_20261222_01/conservation.pdf) and [tables](enrichment/comparison/conservation_8f79c76c_20261222_01) separate partial local CS classification at 0.10 from the complete SNP-level analysis. Counting a repeated lead only once substantially reduces the CS difference.

The [manuscript expansion pilot](script/analysis/slider/SCALE_PILOT.md) tests coverage of changed leads in the Siraj et al. MPRA and audits how many GWAS signal pairs pass the variant overlap checks under both SuSiE 1.0 and Slider NPMLE. The [pilot tables](enrichment/comparison/scale_pilot_65958480_01) use paired denominators. The manuscript's four-model comparison has a separate denominator.

## Local Slider colocalization figures

The [coloc report and SNP explorer](script/plot/coloc/README.md) use the verified combined follow-up. The primary comparison holds the GWAS component fixed and asks whether Slider NPMLE and SuSiE 1.0 rank a different shared SNP first. All fits are treated as converged. Run the following from the project root with a fresh destination.

```bash
Rscript --vanilla script/plot/coloc/report.R slider_fit_npmle_unimod/summaries/followup/both/94cfcce881b98d68571164dbf11a29c1 plot/coloc/slider_94cfcce8_20261222_01
```

Open `index.html` to filter the switches, `coloc_report.pdf` to see all plots, or `tables/primary_switches.csv` to inspect the supported NPMLE cases. The separate `primary_unmatched.csv` lists supported Slider signals without a one-to-one counterpart in comparable regions.

## First steps on a new checkout

Upload `susie_project_rcc.zip` into the original project. The first pass reads the tree and creates a report. Python 3.6+ and its standard library suffice. The archive contains scripts and documentation only. It adds no private results. Use a fresh report for each machine.

```bash
cd /project2/mstephens/wdenault/susie_mix
unzip -n susie_project_rcc.zip
python3 script/maintenance/rcc.py
```

The last lines print the path to `review.zip`. Bring that small file back for the local comparison. Keep the full `files.csv` on RCC. The overview covers individual scripts, hashes, inferred roles, duplicate content, jobs, references, file sizes, dates, EM histories, missing paths, links, access errors and the proposed layout. ZIPs are listed as files. Dependencies built dynamically can be missed. A standalone scan is also possible with just `python3 inventory.py --root . --out inventory/rcc` after uploading that file alone.

### Preserve the history before making changes

With the jobs idle, inspect the preview and make a dated snapshot. Keep snapshots private. They can contain internal filenames and worker logs. They exclude per-gene fits and original genotype and expression data. Preserve those source volumes separately. Check `manifest.csv` and `indexed_only.csv` in each archive and save Slurm accounting while available.

```bash
stamp=$(date -u +%Y%m%dT%H%M%SZ)
python3 script/maintenance/archive_em.py --root . --max-mib 128 --out "archive/em/metadata_$stamp.zip"
python3 script/maintenance/organize.py --move-reviewed
```

After reviewing the report, the next command builds the navigation tree and relocates the reviewed files that match their recorded hashes and have no detected dependency. Use `--apply` alone for navigation without file moves. A missing input remains missing. A conflicting destination stops the operation before moves. A changed or referenced source stays in place.

```bash
python3 script/maintenance/organize.py --apply --move-reviewed
python3 script/maintenance/organize.py --move-reviewed
```

Each applied run logs `layout.csv`, `baseline.csv` and `applied.csv` under `inventory/layout_*`. The second command previews outstanding actions. Preview a reversal of the reviewed file moves with `--restore-reviewed` and add `--apply` to restore unchanged files. Views are independent of these file moves. Never remove a directory recursively through an alias.

### How the layout works

Original paths are authoritative for existing scans and launchers. Scheduler scripts can locate resources relative to their own filename. Execute them at the paths shown in the job guide. The new names for these sources are navigation links. Linux uses relative symlinks. Windows uses directory junctions and hard links for files. A save through a hard link may change the original. Replacing a file can detach a link. Edit the original, run the preview after updates, and inspect conflicts. Copy original trees between machines and rebuild the views locally. Do not sync the generated links or count them as additional scans.

The reviewed physical moves are in [moves.csv](script/maintenance/moves.csv). Existing checksum-protected files and fitted trees retain their paths. Add new files directly to the appropriate real subfolder. Check the navigation map before writing inside a link. The inventory counts every hard-linked filename and skips directory links.

## Current analysis

1. The original SuSiE 1.0 scan supplies the baseline and first MIX initialization. The selected MIX analysis uses round 018. Its round 017 warm starts are required to replay it.
2. For Slider distinguish the smooth plus uniform initialization, the online EM history and the two frozen priors. NPMLE is primary and unimodal is the sensitivity analysis. The deployed runtime in `slider_fit_npmle_unimod/runtime` records the fixed-prior pipeline.
3. [SNP-level MIX](script/generate_summary/susie_mix/README.md) sums alpha over retained codings **inside each single effect**, forms 95% credible sets, and computes purity from the donors' additive dosages. Marginal SNP PIPs combine the active effects. Identical sets count once. Different effects may overlap. A coding share describes posterior mass, without a calibrated test for non-additivity.
4. The historical simulation audit reproduces the [purity plot](plot/simulation/small_delta/native_purity.png) from the uniform-prior summaries. It covers 49,600 nonzero-delta phenotypes, including mixed magnitudes. Each original method used its own coding for purity. Use the matched rerun to isolate the CS selection rule and the LD definition.
5. Interpret a GTEx CS gain as a difference in retained sets. Assess power using simulated causal SNPs, separately from coverage, size and the fraction passing the LD threshold. Keep the denominator fixed across paired methods.

```bash
Rscript --vanilla script/simulation/small_delta/audit_native.R
Rscript --vanilla script/plot/simulation/native_purity.R
```

## Matched simulation rerun

**Focused GTEx simulation.** [gtex_pve.zip](gtex_pve.zip) runs 10% and 20% total PVE plus separate null controls. The [run guide](script/simulation/weak_gtex/FOCUSED.md) explains the 30,000 phenotypes, 90,000 planned fits, matching and output tables. Rebuild with `python3 script/simulation/weak_gtex/build.py --focused`. It uses [grid_pve.R](script/simulation/weak_gtex/grid_pve.R) and the separate default ID `pve10_20`. The original low-PVE ZIP remains available below. The two studies overlap at 10% PVE and on the null draws.

**GTEx weak effects and nulls.** Use [weak_gtex.zip](weak_gtex.zip) and the [RCC guide](script/simulation/weak_gtex/README.md). From the existing project root run `bash weak_gtex/run.sh preflight` after extraction, then `pilot` and `full`. The 400 draws compare the September additive fit with the deployed Slider engine using a point mass at zero or the frozen NPMLE prior. They cover 150, 250 and 500 donors and 0–10% PVE. The primary outcome is Gaussian on the analysis scale. The separate rank sensitivity is optional. Preserve the manifest and gene-specific fit budgets. Rebuild with `python3 script/simulation/weak_gtex/build.py`. This workflow writes plans and checkpoints under `simulation/weak_gtex/` and self-contained reports under `summary/simulation/weak_gtex_<id>_<mode>/`.

The [reference plot](plot/simulation/weak_gtex/reference_65717571_v1/purity.html) and [reference table](plot/simulation/weak_gtex/reference_65717571_v1/reference.csv) use **completed run 65717571**. They separate the original 49,600 phenotypes, the extended 56,000, 3,600 cells overlapping the new design and strictly additive controls. These are earlier fits with standardized predictors and the previous optimizer. Regenerate with `Rscript --vanilla script/plot/simulation/weak_gtex_reference.R reference_65717571_v2`.

**Why did the previous purity plot show a gain?** The [breakdown by true effect and baseline CS status](script/analysis/credible_sets/PURITY_ATTRIBUTION.md) separates the original uniform-prior plot, the GTEx increase in CS counts and paired simulations with no detected departure from additivity. It uses saved results only. Rebuild with a new ID using `Rscript --vanilla script/analysis/credible_sets/purity_attribution.R purity_attribution_65717571_v2`.

**Does filtering improve power under additivity?** The [historical purity explorer](plot/simulation/small_delta/historical_purity_65717571_v1/historical_purity.html) opens on the 6,400 true additive phenotypes from report 65717571. Compare 95% sets before filtering with seven strict cutoffs. The [additive estimates](summary/simulation/historical_purity_65717571_v1/additive.csv) and [all strata](summary/simulation/historical_purity_65717571_v1/estimates.csv) distinguish the proportion of sets retained from causal recovery, net changes in covered and uncovered sets, and paired changes in power. Slider uses fitted coding and MIX uses historical coding-first purity. An unfiltered coding-first MIX baseline was not saved. Choose “All nonzero” to return to the 49,600-phenotype historical pool.

The [analysis](script/analysis/credible_sets/historical_purity.R) pairs by simulation replicate and cell. Each causal SNP counts once per phenotype for power. Each retained set contributes separately to coverage. Paired 95% Monte Carlo intervals cluster the 400 replicates into 200 sign-balanced blocks. The change column compares the method-minus-SuSiE power gap after filtering with the same gap before filtering. The gained, lost and overlap fields use saved SNP identities at 0.50 only. Rebuild from the project root with a fresh identifier, then verify the manifests and controls.

```bash
Rscript --vanilla script/plot/simulation/historical_purity.R historical_purity_65717571_v2
Rscript --vanilla script/analysis/credible_sets/check_historical_purity.R historical_purity_65717571_v2
```

**Reproducing the historical 49,600-phenotype purity plot.** The [matched comparison](plot/simulation/small_delta/uniform_49600_65717571_v1/uniform_49600.pdf) and [paired contrasts](summary/simulation/uniform_49600_65717571_v1/contrasts.csv) hold the uniform-prior draws fixed across purity definitions. Page 1 pools K = 1–4 and pages 2–5 separate the four counts. This includes all seven nonzero magnitudes and mixed magnitudes, excluding the 6,400 added additive controls. The step from historical MIX to coding-first dosage LD also deduplicates identical SNP sets. The subsequent step sums coding probabilities before building sets. Rebuild with a new ID using `Rscript --vanilla script/plot/simulation/uniform_49600.R uniform_49600_65717571_v2`.

**Power and coverage by causal count.** Use the [interactive report](plot/simulation/small_delta/by_k_purity_65717571_v1/by_k_purity.html) or [33-page PDF](plot/simulation/small_delta/by_k_purity_65717571_v1/by_k_purity.pdf) for K = 1–4 and pooled results. Pages 1–2 show |δ| = 0.50. Pages 7–8 pool each experiment's full design at 10–40% PVE. The [analysis notes](script/analysis/credible_sets/BY_K_PURITY.md) explain the different weights, missing observations and checks against the original and RCC results.

**One causal SNP across purity cutoffs.** Compare the original experiment and paired run 65717571 in the [interactive plots](plot/simulation/small_delta/k1_purity_65717571_v1/k1_purity.html) or [27-page PDF](plot/simulation/small_delta/k1_purity_65717571_v1/k1_purity.pdf). Choose a signed effect or pool the signs, then compare PVE levels and the rules used to calculate purity. The [analysis notes](script/analysis/credible_sets/K1_PURITY.md) document the denominators, reproducibility checks and [tables](summary/simulation/k1_purity_65717571_v1).

**Completed paired run 65717571.** See the [three-page simulation review](plot/simulation/small_delta/paired_snp_65717571_v1/paired_snp_review.pdf) and [analysis notes](script/analysis/credible_sets/PAIRED_SNP_REVIEW.md). The [tables and provenance](summary/simulation/paired_snp_65717571_v1) link the 400 paired draws to the GTEx count comparison and distinguish repeated coverage of the same SNP from power. Rebuild the review from the synced files in R without submitting jobs or refitting.

Use `delta_mix_snp.zip` for a fresh matched experiment. This includes the earlier paired comparison and adds a second summary of the same MIX fit. Run one full design. The old `delta_paired.zip` remains unchanged. The [simulation notes](script/simulation_slider_small_delta/paired/README_snp.md) explain the outputs. Rebuild from the source checkout with `python3 script/simulation_slider_small_delta/paired/build.py --mix-snp`.

```bash
unzip -n delta_mix_snp.zip
module load R/4.2.0
module load gsl
unset R_LIBS
export R_LIBS_USER="$HOME/R/frozen_slider_001_R42"
Rscript --vanilla delta_mix_snp/run.R preflight &&
Rscript --vanilla delta_mix_snp/run.R pilot
# After the pilot report is successful
Rscript --vanilla delta_mix_snp/run.R full
```

This uses the archived `uniform_full` and `previous_full` plans, the same 400 GTEx LD draws and a 21-tissue NPMLE pool excluding Kidney and sex-specific tissues. The 140 cells per draw include zero and both signs through magnitude one. The full rerun requests 224,000 fits and writes to `output/slider_small_delta/paired_snp_full`. Start with `summary/mix_dosage_pooled.csv`. Compare unfiltered recovery with common dosage LD thresholds above 0.50 through 0.99. Examine the corresponding coverage and sizes, then compare the coding-first and SNP-first summaries.

## Reproduction checklist

Keep a run ID, source revision, package versions, prior file and checksum, random seed, genotype build, donor and SNP QC rules, exclusions, runtime receipts and output manifest with each new study. Record the table and script behind every manuscript figure. Test regenerated reports against known counts before updating the paper. See [maintenance and release checks](script/maintenance/README.md).
