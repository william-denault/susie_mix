# SuSiE 1.0 and the two Slider priors

The primary comparison is **Slider NPMLE versus additive SuSiE 1.0**. Unimodal Slider versus the same baseline is a sensitivity analysis. Both run by default. Set `export FU_METHODS=npmle` before submission for primary results alone. The workflow reads the completed scan in `slider_fit_npmle_unimod/current/` and the baseline in `results/GENE.rds`. It writes separate outputs without refitting the eQTL models. It uses the existing frozen `runtime/slider_em_utils.R` and `runtime/agreement_functions.R`. The checksum check covers both.

## Run on RCC

Upload `slider_followup_gwas_rcc_2026-12-17.zip` to your home directory. This archive includes the scripts, three original UCSC downloads and their GRCh38 BED files. From the project root, update the bundled follow-up scripts and launchers while preserving any existing data files. Save any local edits to those scripts first.

```bash
cd /project2/mstephens/wdenault/susie_mix
zip="$HOME/slider_followup_gwas_rcc_2026-12-17.zip"
unzip -o "$zip" 'script/*' 'job/*' -d .
unzip -n "$zip" 'data/*' -d .
bash job/slider_followup.sh check
sha256sum -c data/slider_enrichment_coloc/TRACK_SHA256SUMS.txt
```

If a checksum fails, inspect the listed files before submission. Choose one of the following runs.

**From GWAS downloads through both analyses** needs no prior GWAS fine-mapping. Read [GWAS setup, settings and resource requirements](GWAS_GUIDE.md) first. The starter uses Alzheimer’s disease, Crohn’s disease and platelet count. Each GWAS fit supplies the same evidence to all eQTL methods and tissues. Combined mode also scores the functional annotations of SNPs that exchange first place under H4.

```bash
bash job/slider_gwas.sh submit both
bash job/slider_gwas.sh status
bash job/slider_followup.sh status both
```

**Enrichment across the full scan** needs no GWAS files.

```bash
bash job/slider_followup.sh submit enrichment
bash job/slider_followup.sh status enrichment
```

**Reusing a previous GWAS run** is optional. The follow-up launcher reads `FU_GWAS_DIR/gwas.csv`, then defaults to `FU_INPUT/gwas.csv` or the last collected run in `FU_INPUT/latest_gwas.txt`. For the old EM analysis, index the directory with trait subdirectories first. Skip this Python step when the manifest already exists.

```bash
python3 script/analysis_slider_npmle_unimod/index_followup_gwas.py \
  /path/to/frozen_job/analysis_001 data/slider_enrichment_coloc
bash job/slider_followup.sh submit both
bash job/slider_followup.sh status both
```

**Coloc only** uses the same GWAS manifest and skips genes absent from it. Run `bash job/slider_followup.sh submit coloc`. It does not produce functional scores. The prior EM screen can limit which GWAS regions exist. This does not limit enrichment in the other two modes. Check `gwas_index_audit.csv` and `gene_inventory.csv` for coverage. The archive contains no private fits, LD or GWAS releases.

## What to examine

Start in `all_reported/primary_npmle_vs_susie1.0/`. The sibling `sensitivity_unimodal_vs_susie1.0/` contains the secondary summaries. The parent directory keeps combined summaries and detailed rows for both comparisons. Positive paired differences favor Slider for the metric indicated. Interpret segmental duplications as structural context.

The output root is `slider_fit_npmle_unimod/summaries/followup/<mode>/`. The file `latest_verified.txt` contains the path of the last run that passed verification. Check its `run_summary.csv`, `inputs.csv` and `settings.csv`. The two result folders use different inclusion rules.

* **all_reported** includes every reported CS in every available fit. There is no additive association, lfsr or changed-lead screen. The analysis uses the full component alpha vector for each reported CS, including mass outside that CS. A fitted zero-CS region remains in the audit. Latent components that produced no CS never count as discoveries.
* **purity_gt_0.5** selects minimum absolute correlation strictly above 0.5 on both sides, then rematches. Start here for comparisons with the existing CS count panel. The saved additive fits include many lower-purity CSs. That difference affects both the denominator and the definition of new signals.

| Question | Output and selection |
|---|---|
| Is there enrichment across the full PIP distribution? | Read `pip_enrichment.csv` and `pip_contrasts.csv` in the all-reported scope. Includes comparable fits with no CS. Select `All tissues` for pooled estimates or an individual tissue. [Comparison with Wang et al.](FOLLOWUP_ENRICHMENT.md) |
| Does support shift across all comparable signals? | In `enrichment_contrasts.csv` compare `slider_vs_additive_comparable` and `paired_shared`. The former includes discoveries and losses. The latter holds the signal fixed. |
| Are extra CSs enriched? | In `enrichment_summary.csv` check the Slider `additional` and `shared` groups against local background. In the contrasts read `additional_vs_shared` and `clean_additional_vs_shared`. |
| Is an extra signal special within the same region? | Compare `extra_disjoint_vs_shared` with `extra_disjoint_vs_shared_within_region`. The latter gives each contributing gene and tissue one vote and requires measured scores on all contributing CSs for each metric. |
| Does changing the lead improve functional support? | In `enrichment_contrasts.csv` read `paired_changed_lead` versus `paired_same_lead`. Inspect `delta_A` for posterior movement and `delta_lead` for the lead itself. |
| Does a changed lead alter the most likely shared SNP? | Filter `coloc_switches.csv` to `comparison = matched`, `supported_switch = TRUE`, `changed_lead = TRUE`. Compare the top probabilities, the two cross-probabilities and `follows_both_leads`. Check `switch_annotations.csv` in combined mode. |
| Does a new or disjoint signal change the interpretation? | Read `coloc_summary.csv` by group, and `coloc_change_summary.csv` separately for `matched` and `best_per_gwas_signal`. New CSs have their own H4 and top SNP in `coloc_pairs.csv`. A zero-CS fit has no paired H4. |
| Are the four examples covered? | `example_pairs.csv` and `example_changes.csv` select ERAP2, HLA-DQA2, NPIPB2 and RHD from the available results. Check the trait and dataset identifiers. Missing evidence is not a negative result. |

The two Slider analyses reuse the same additive evidence. Keep the `method` column when grouping. The pooled enrichment rows use `tissue = All tissues`. Tables for contrasts or switches can be absent if no comparison qualifies. Check `regions.csv`, `signals.csv`, `fit_counts.csv`, `signal_counts.csv`, `coloc_coverage.csv` and `coloc_audit.csv` for missing models, unverifiable BFs, ties and low coverage. Nonconverged fits remain flagged. Match donor IDs where available. Equal counts alone leave donor identity uncertain.

[CS matching and eligibility](FOLLOWUP_FITS.md) · [Enrichment estimands and uncertainty](FOLLOWUP_ENRICHMENT.md) · [Coloc and the GWAS importer](FOLLOWUP_COLOC.md)

## Bring your own annotations or GWAS fine-mapping

Set `FU_INPUT` to an input directory before submission to use another panel. Manifest paths are relative to that directory or absolute. Keep the original BEDs and provenance together. Use plain text or supply the R package `R.utils` for compressed input. Use exact gene and tissue labels from the current scan.

Example `annotations.csv` entries for **additional data you supply** follow. Use only rows with real files. The three bundled annotations cover pooled DNase clusters, 100-way phastCons elements and segmental duplications. They are distinct from the assay-specific examples below.

```csv
annotation,format,path,tissue,missing,build
mpra_abs_effect,variants,mpra_blood.csv,Blood,unknown,GRCh38
atac_peak,bed,blood_peaks.bed,Blood,zero,GRCh38
atac_peak,bed,liver_peaks.bed,Liver,zero,GRCh38
independent_eqtl_pip,variants,external_finemap.csv,Blood,unknown,GRCh38
phyloP,bedgraph,phyloP.bedGraph,*,unknown,GRCh38
structural_variant,bed,sv_regions.bed,*,zero,GRCh38
splice,variants,splice.csv,*,unknown,GRCh38
loss_of_function,variants,lof.csv,*,unknown,GRCh38
```

* `bed` uses headerless tab-separated chromosome, start and end. Intervals may overlap. `bedgraph` needs a fourth numeric score and nonoverlapping intervals. Both use zero-based half-open coordinates and query the SNP position.
* `variants` uses a header with `snp,value` or `gene,snp,value`. Use a single score per key. E.g. `ERAP2,chr5_96200000_A_G_b38,0.7` illustrates the format only. Supply 1-based GRCh38 positions with REF and ALT in that order. The optional PLINK counted allele is validated and removed. No automatic liftover, allele complementation, rsID or position-only matching occurs.
* `*` applies to every tissue. For tissue-specific annotations, use separate entries with the same annotation name and different tissue labels. Use explicit zeros for measured negatives. Absent variants remain unknown unless `missing=zero` explicitly declares exhaustive membership. For the [blood MPRA study](https://www.nature.com/articles/s41588-024-01896-3), a list of significant variants alone cannot define all tested negatives. Keep an assay coverage indicator and use the tested denominator. Check independence and tissue alignment of external fine-mapping.
* For GWAS outside the earlier panel, give one file per gene and trait in `gwas.csv` as below. Each file needs `signal,snp,lbf` with one row per component and variant. Use absolute natural log BFs relative to the null across the complete common fine-mapped window, e.g. one `lbf_variable` row for each reported GWAS SuSiE component. Do not restrict to leads, CS SNPs, significant hits or SNPs shared with GTEx. Include a release identifier in `trait` when comparing datasets.

```csv
gene,trait,format,path,build
ERAP2,crohns_release1,long,gwas/ERAP2_crohns.csv,GRCh38
HLA-DQA2,alzheimers_release1,long,gwas/HLA-DQA2_ad.csv,GRCh38
```

## Settings, checks and restarts

The Slurm launcher uses the existing pi-dfreedman account, caslake, R/4.2.0 and gsl. R needs `data.table`. The optional preparation scripts use Python 3.9+ standard library. Use `FU_R_LIBRARY` for a different R library or `SLURM_ACCOUNT` for another account. Preparation indexes tracks by chromosome. By default 96 workers, at most 10 concurrent, process blocks of up to 24 genes with 24 GB per worker. Two 40 GB summary jobs follow, then verification. Each job has 23 hours. Override `FU_WORKERS` and `FU_PARALLEL` as needed. Read the per-stage logs in `logs/`. Slurm submission and verification are separate steps.

Reissue the same submit command after failed jobs leave the queue. Each completed block is written atomically. Reuse depends on the input paths, sizes and modification times, analysis code, configuration and evidence digests. Input changes generate a new output directory. Use `FU_OUT` to change the output root. Keep fits, inputs and scripts fixed during the run. A previously verified run may predate the current jobs.

Default `FU_BOOTSTRAP=1000` samples chromosome-specific 1 Mb TSS bins with replacement, keeping tissues together. Boundaries can separate correlated genes, so a complete `loci.csv` with `gene,locus` for every gene in the scan can substitute study-specific genomic blocks. Set `FU_ANNOTATION_MASS` for partial assays (0.8), `FU_MIN_SNPS` (100), `FU_MIN_MASS` (0.9), `FU_H4` (0.8), `FU_P1`, `FU_P2` (both 0.0001) and `FU_P12` (0.00001) before submission. For a prior sensitivity analysis, repeat with `FU_P12=0.000005` or `0.000001` and retain each run directory.

For an offline test from the project root run `Rscript --vanilla script/analysis_slider_npmle_unimod/tests/test_followup_pipeline.R`. This creates temporary fixtures only. To execute serially on real data use `Rscript --vanilla script/analysis_slider_npmle_unimod/followup.R both run`. Do not start a serial run alongside Slurm on the same output directory.

## Optional saved-lead check

To reproduce the lead-only figures with the starter panel, run these commands in order.

```bash
Rscript --vanilla script/analysis_slider_npmle_unimod/followup_inventory.R
Rscript --vanilla script/analysis_slider_npmle_unimod/followup_leads.R
Rscript --vanilla script/analysis_slider_npmle_unimod/followup_lead_plot.R
```

`Rscript --vanilla script/analysis_slider_npmle_unimod/followup_leads.R` uses the completed agreement summaries and the starter BED panel. It writes `output/slider_followup_leads/`. The fractions measure lead overlap with public intervals, without local background adjustment. These summaries cannot resolve ties. The within-region rows compare mean overlap for extra disjoint versus shared Slider leads in the same region. They count regions, while other rows count CSs. The optional script supports only global binary BED tracks with known absence. The full analysis supports all the formats above.

After preparing the MPRA panel, run `Rscript --vanilla script/analysis_slider_npmle_unimod/mpra_leads.R` to gauge assay coverage of the saved leads. In `output/slider_mpra_check/saved_lead_coverage.csv`, `measured` counts lead observations with a published test and `both_measured` counts matched pairs with tests at both candidates. The latter is repeated on the two model rows. The same SNP may lead more than one CS, and a saved winner can be tied. Check denominators before comparing rates.
