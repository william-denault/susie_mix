# Optional Pan-UK Biobank and FinnGen GWAS panels

Use these as separate extensions to the SuSiE Slider NPMLE versus SuSiE 1.0 colocalization run. Both use the same GWAS likelihood for each eQTL model. All examples start from the RCC `susie_mix` project after installing the GWAS bundle. The launcher checks Python and loads the existing R environment on compute nodes. A plan lists the selected inputs before any heavy work.

## Pan-UK Biobank

The default pilot uses albumin, C-reactive protein, eosinophils, mean corpuscular volume, ICD-10 E11 and I25. These six files total 14.28 GB compressed. The full selectable panel has 207 traits and requires 468.62 GB just for the compressed inputs. Allow extra space for chromosome tables, LD, fits and logs. Use small batches with fresh identifiers and inspect the yield in distinct loci before expanding.

```bash
unset GWAS_TRAITS
export SCALE_RUN=panukb_pilot_01
bash job/enrichment/slider_gwas_coloc.sh plan panukb
bash job/enrichment/slider_gwas_coloc.sh submit panukb
bash job/enrichment/slider_gwas_coloc.sh status panukb
```

To choose specific traits, look up their IDs in `panukb_207.tsv` or with the launcher. For example, use three blood cell traits for a separate batch.

```bash
bash job/enrichment/slider_gwas_coloc.sh list panukb
export GWAS_TRAITS=panukb_continuous_30120,panukb_continuous_30130,panukb_continuous_30140
export SCALE_RUN=panukb_blood_01
bash job/enrichment/slider_gwas_coloc.sh plan panukb
bash job/enrichment/slider_gwas_coloc.sh submit panukb
```

The pinned subset of the [AWS phenotype manifest](https://pan-ukb-us-east-1.s3.amazonaws.com/sumstats_release/phenotype_manifest.tsv.bgz) requires both sexes and EUR phenotype QC PASS. It includes 21 biomarkers, 124 continuous traits with inverse-normal transforms (`irnt`, `combined_medadj_irnt`, `medadj_irnt`), 24 ICD-10 traits and 38 phecodes. The [Pan-UKB field guide](https://pan.ukbb.broadinstitute.org/docs/per-phenotype-files/index.html) explains the counts and coding. The subset includes correlated phenotypes and overlapping subjects. The manifest's independent-set flag is supplied for sensitivity analyses. Some core studies also include UK Biobank. Do not count those as independent replications. Follow the [project's requested citation and acknowledgements](https://pan.ukbb.broadinstitute.org/downloads/index.html).

The adapter requires `low_confidence_EUR=false`, EUR ALT effect estimates and positive EUR standard errors. It excludes missing or invalid EUR frequencies. Case and control frequencies are weighted by sample counts. It converts `neglog10_pval_EUR` to ordinary probability for audit. Signed z scores are computed downstream from beta and SE. It uses the [UCSC hg19-to-hg38 chain](https://hgdownload.soe.ucsc.edu/goldenPath/hg19/liftOver/) for unique single-base liftovers and complements alleles on reverse mappings. Non-autosomes and multi-base alleles are excluded.

## FinnGen

Follow [FinnGen's official access procedure](https://www.finngen.fi/en/access_results) and put the authorized [R13 summary statistics manifest](https://finngen.gitbook.io/documentation/data-download) on RCC. No form is submitted or terms accepted by these scripts. Use the unmodified TSV or a subset of its rows with the same header. Required columns are `phenocode`, `phenotype`, `num_cases`, `num_controls` and `path_https`. Only canonical R13 object URLs are accepted. Do not include access tokens or signed links. An optional `md5` column can pin individual releases.

```bash
export FINNGEN_MANIFEST="$HOME/finngen_R13_manifest.tsv"
export GWAS_TRAITS=finngen_i9_chd,finngen_g6_alzheimer,finngen_t2d,finngen_m13_rheuma
export SCALE_RUN=finngen_pilot_01
bash job/enrichment/slider_gwas_coloc.sh plan finngen
bash job/enrichment/slider_gwas_coloc.sh submit finngen
bash job/enrichment/slider_gwas_coloc.sh status finngen
```

These pilot IDs cover major coronary heart disease, Alzheimer's disease, type 2 diabetes and rheumatoid arthritis. Select other endpoints with `bash job/enrichment/slider_gwas_coloc.sh list finngen` and a new run ID. The adapter reads R13 case-control endpoints with both counts positive. It uses [FinnGen GRCh38 summary statistics](https://finngen.gitbook.io/documentation/data-description) with ALT as the effect allele, `beta`, `sebeta` and `af_alt`. It does not import precomputed credible sets or their marginal PIPs. Use the [FinnGen publication guidelines](https://finngen.gitbook.io/documentation/data-download) including the participant and investigator acknowledgement.

## Interpretation and LD

For quantitative traits we use the EUR phenotyped sample count. For binary traits we approximate effective N by 4 × cases × controls / (cases + controls). Both are study-level approximations. The pipeline fits SuSiE-RSS using the common signed LD workflow. Assess coverage and LD inconsistency in the fit audits, especially for the Finnish founder population. A generic European reference is a sensitivity screen. For manuscript inference, rerun with an appropriate cohort reference and a new identifier. The existing PLINK interface accepts `GWAS_LD_BFILE` with the GRCh38 external files, `GWAS_LD_ANCESTRY=EUR`, `GWAS_LD_BUILD=GRCh38` and optional `GWAS_LD_KEEP`. For FinnGen prefer matched Finnish LD. Pan-UKB's [in-sample Hail matrices](https://pan.ukbb.broadinstitute.org/docs/hail-format/index.html) are in GRCh37. These are not PLINK genotypes and this adapter does not ingest them. Keep the original 100 SNP and 90% common-mass coverage requirements for colocalization.

## Reuse and checks

Original releases and receipts go to `raw/gwas/<trait_id>/` under the selected input root. The Pan-UKB chain goes to `raw/chains/`. Downloads resume with 32 MiB byte ranges and verify the complete object against the Pan-UKB manifest or the Google object digest. Set `FINNGEN_DIR` or `PANUKB_DIR` to use a shared folder of pre-staged files with original basenames. With these variables set, missing local sources fail rather than initiating a remote transfer. A local FinnGen file without a supplied MD5 uses first-import SHA-256 and MD5 as its pinned identity. After installation, keep those paths accessible to workers or unset the pre-staging variable and use the frozen copy. FinnGen still requires its manifest. Derived chromosome tables, row counts, original metadata, checksums and a READY marker go to `derived/gwas/<trait_id>/`. Changed inputs require a separate data root. Keep the same settings and use the launcher's `resume` for interrupted runs.

For manual checks from the same project root, using Python 3.9 or later with the standard library, run

```bash
module load python/3.11.9
p=script/analysis/slider/gwas_panels
python3 -B "$p/test_panels.py"
python3 -B "$p/panels.py" --panel panukb --details
python3 -B "$p/panels.py" --panel finngen --details
```

The tests exercise the two Pan-UKB header layouts, reverse liftovers, effective sample sizes, Finnish allele orientation, receipt checks, changed-input rejection and HTTP range recovery on synthetic data. To reproduce the panel selection from the pinned AWS original run `python3 -B "$p/build_panukb.py" phenotype_manifest.tsv.bgz new_panel.tsv`. This step is optional. No full-size archive is needed for tests.
