# RCC run from public GWAS files to coloc

The main analysis compares Slider NPMLE with the saved additive SuSiE 1.0 scan. Unimodal Slider is a sensitivity analysis. Every comparison uses the **same fitted GWAS signals** for a given gene and trait. There is no need for previous GWAS SuSiE results.

## Start here

Extract the full ZIP and check the manifests as described in [the follow-up guide](FOLLOWUP_GUIDE.md). Run these commands from `/project2/mstephens/wdenault/susie_mix` on RCC.

```bash
bash job/slider_gwas.sh submit both
bash job/slider_gwas.sh status
bash job/slider_followup.sh status both
```

The default covers all autosomal scan genes for Alzheimer's disease, Crohn's disease and platelet count. These are starting points for HLA-DQA2, ERAP2 and blood-related questions. Platelet count is an example blood trait. The panel does not directly test RHD deletion or NPIPB2 protein abundance. A dedicated pQTL dataset is needed for that protein question. The four examples are views of the full analysis, without any special inclusion rule.

* `submit both` downloads and prepares the GWAS and LD inputs, prepares the authors' MPRA assays, runs SuSiE RSS, collects its evidence and submits the combined enrichment and coloc jobs with dependencies. The **enrichment** step includes the full scan independently of the GWAS screen. Combined mode requires a successful GWAS collection. An unavailable public source blocks the dependent jobs.
* `submit` alone runs the GWAS stages through the creation of `gwas.csv`. `submit coloc` adds coloc without enrichment. `bash job/slider_followup.sh submit enrichment` runs enrichment independently. See [MPRA preparation](FOLLOWUP_ENRICHMENT.md) to include the assays when running independently.
* For compute nodes without internet access, first run `bash job/slider_gwas.sh download` on a network-enabled transfer node sharing the project filesystem. This command runs the transfers in the foreground and also prepares the small MPRA panel. Use the same exported settings on both nodes. Then run `submit both`. Staged, verified originals are reused. To exclude MPRA use `export FU_MPRA=0` before downloading and submitting.
* No submission command waits for jobs to finish. Review the status commands, the run logs, `gwas_counts.csv` and the verified analysis pointer described below.

## Requirements

The project needs the completed fixed-prior scan with its original runtime and additive results. The launcher uses Slurm, account `pi-dfreedman` (override with `SLURM_ACCOUNT`), caslake, R/4.2.0, gsl, Bash, flock and sha256sum. Python 3.9 or later with the standard library is required on the submitting and compute nodes. Set `GWAS_PYTHON` to an absolute Python executable if needed.

GWAS workers require R packages `data.table` and `susieR` with `susie_rss` and `estimate_s_rss`. The preparation job checks both before the heavy jobs start. If needed, point `GWAS_R_LIBRARY` at a compatible R library. The independent eQTL follow-up requires `data.table` and can use `FU_R_LIBRARY`. The launcher leaves existing software in place. For automatic LD preparation, use a recent PLINK 2 with Zstandard support. It looks for `GWAS_PLINK2` (absolute executable), then `plink2` on PATH, then the scan manifest's original data directory. A compatible external panel bypasses this step.

The starter downloads roughly 2.8 GB of compressed GWAS files and 3.5 GB for LD. Budget substantially more space for uncompressed tables, decompressed temporary files, permanent genotypes, fitted windows and output tables. Other panels can be much larger. Check the data provider's terms and available quota before expanding to many traits.

## Dedicated inputs and frozen runs

All paths below are under `data/slider_enrichment_coloc/`. Use `FU_INPUT` to select another root containing the annotations. The archive's track checksums are relative to the project root.

| Path | Contents |
|---|---|
| `raw/annotations/ucsc_hg38/` | Original UCSC archives and source provenance shipped in the full ZIP |
| `raw/annotations/mpra/` | [Wang et al. MPRA](https://japan-omics.jp/downloads) tables, readme and download records |
| `raw/gwas/<trait>/`, `raw/chains/`, `raw/ld/` | Original GWAS, any UCSC coordinate chains and public reference files with checksums |
| `derived/annotations/`, `derived/gwas/`, `derived/ld/` | GRCh38 tracks, harmonized statistics and filtered reference genotypes |
| `annotations.csv`, `mpra_annotations.csv` | Track manifests with measured versus unknown status |
| `runs/starter_v1/` | Fixed targets, settings, logs, fitted objects, audit tables and coloc input manifest |
| `latest_gwas.txt` | Path of the last collected GWAS run, which may predate the current jobs |

Raw files retain their downloaded bytes. The ZIP packages the project's three original GWAS registry and parser files in `script/analysis_slider_npmle_unimod/gwas_support/`, isolating them from other analyses. The checkout can also use the existing copies under `script/analysis/`.

## Change the analysis

List the 47 automatically downloadable European-ancestry trait IDs with `bash job/slider_gwas.sh list`. The following example selects a subset, runs the main comparison alone and uses a separate run directory.

```bash
export GWAS_RUN=crohn_chr5
export GWAS_TRAITS=crohn
export GWAS_CHROMS=5
export FU_METHODS=npmle
bash job/slider_gwas.sh submit both
```

A chromosome restriction affects GWAS and coloc coverage only. For every automatic trait in a new run, set `export GWAS_TRAITS=$(bash job/slider_gwas.sh list | paste -sd, -)`. Check each release before undertaking a large run. T2D requires an authorized file supplied separately. See [source selection, staging and sample sizes](GWAS_STATS.md).

By default a gene's window is the saved cis radius plus `GWAS_PADDING=100000` bp on each side of its TSS. In this scan that gives ±600 kb. The significance screen uses GWAS statistics alone, with at least one eligible SNP at two-sided P ≤ 5 × 10⁻⁸. Set `export GWAS_SCREEN_P=1` to attempt every window, which increases computation considerably. **Every selected window keeps all eligible SNPs**, including nonsignificant ones. Each GWAS fit uses signed LD from a [public European reference](GWAS_LD.md) of 525 donors by default. Ancestry matching and consistency checks cannot remove all reference-panel error. The 80% LD coverage threshold, maximum discrepancy statistic of 0.1 and limit of 10,000 SNPs are configurable. The [fine-mapping guide](GWAS_FINEMAP.md) explains the checks, external LD options and audit statuses. Inspect failed windows, particularly near the MHC and structurally complex loci.

To use a different reference after confirming ancestry, build and unrelated individuals, set the following values. The chromosome placeholder is optional for a genome-wide file.

```bash
export GWAS_RUN=matched_ld
export GWAS_LD_BFILE='/path/to/eur/chr{chr}'
export GWAS_LD_BUILD=GRCh38
export GWAS_LD_ANCESTRY=EUR
# Optional two-column FID/IID subset
export GWAS_LD_KEEP='/path/to/eur/unrelated.keep'
bash job/slider_gwas.sh submit both
```

## Throughput and restarts

All jobs request one CPU and up to 23 hours. The initial R job checks settings and writes a stable target list. GWAS and LD preparation then run in parallel as 12 GB arrays with at most two traits and three chromosomes running respectively. The 40 GB fine-mapping array assigns each chromosome, trait and worker once, distributing tasks over at most `GWAS_SLOTS=96` slots with `GWAS_PARALLEL=6` active at once. `GWAS_SHARDS=1` uses one worker per trait and chromosome. With a dense trait, increase both shards and available slots in a new run to split the largest chromosomes. Each shard reads the chromosome once. Stay within cluster submission limits when chaining the follow-up array.

Reissue the same command after a failed job leaves the queue. Consistent downloads and completed fits are reused. Keep inputs unchanged and use a new `GWAS_RUN` for different traits, windows, thresholds, shards or reference data. Use a separate data root to change an upstream release. The collector requires an audit row for every target and checks the identity and dimensions of each accepted BF file. If no usable GWAS signal survives it writes the audit and stops. A skipped window provides no evidence about colocalization.

For a completed run, reuse its manifest directly without downloading or fitting again.

```bash
export FU_GWAS_DIR="$PWD/data/slider_enrichment_coloc/runs/starter_v1"
bash job/slider_followup.sh submit both
```

The combined results are under `slider_fit_npmle_unimod/summaries/followup/both/`. Read `latest_verified.txt` for the verified run path. Open `all_reported/primary_npmle_vs_susie1.0/` first. For a changed shared SNP, examine `coloc_switches.csv`, support for H4 in **both** models, the cross-probabilities, retained mass and `switch_annotations.csv`. Keep matched signals separate from best-signal changes and additional CSs. See [coloc interpretation](FOLLOWUP_COLOC.md).
