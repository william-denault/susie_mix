# GWAS fine-mapping for the Slider comparison

Fit one GWAS model per gene window and trait. All tissues and all three eQTL models use the same GWAS component evidence for that gene. The GWAS worker never reads eQTL effects, credible sets or lead SNPs. The scan manifest defines the genes, their transcription start sites and their cis windows. The default padding adds 100 kb on each side for GWAS fine-mapping.

## Inputs and execution

Use the RCC launcher to prepare the run, schedule workers and collect the results. For debugging a single worker, run the following from the bundle root after preparing the inputs.

```bash
Rscript --vanilla script/analysis_slider_npmle_unimod/finemap_gwas.R \
  "$ROOT" "$RUN" crohn 1 1 4
```

Here `ROOT` is the dedicated data directory and `RUN` contains the frozen `targets.csv`. The example processes chromosome 1, worker 1 of 4, taking every fourth row within that chromosome from the first one. The last two arguments default to 1 and 1. Workers require R with `data.table` and `susieR` exporting `susie_rss` and `estimate_s_rss`. Each worker loads its chromosome tables once and reads the needed blocks from a [variant-major PLINK BED](https://www.cog-genomics.org/plink/1.9/formats#bed). No genotype export or LD matrix is written to disk.

* [Summary statistics](GWAS_STATS.md) come from `ROOT/derived/gwas/<trait>/chrN.tsv`. The worker requires a completed release with a `READY` marker.
* [Default LD](GWAS_LD.md) comes from `ROOT/derived/ld/chrN.{bed,bim,fam,READY}`. This small European panel is an approximation. Use ancestry-matched in-study or larger reference data when available.
* For an existing autosomal reference, set `GWAS_LD_BFILE` to its absolute prefix without the extension. A literal `{chr}` expands to 1 through 22, e.g. `/project/panel/chr{chr}`. Declare `GWAS_LD_BUILD=GRCh38` and `GWAS_LD_ANCESTRY=EUR` after checking both. Optionally set `GWAS_LD_KEEP` to a two-column FID IID list with or without a header. Supply unrelated individuals only. The worker checks sample identifiers, BED size and encoding, and requires at least 100 selected individuals.

## Selection and quality checks

1. Within each inclusive GRCh38 interval, keep A/C/G/T single-base substitutions with finite beta and positive finite SE. Remove A/T and C/G pairs, all copies of duplicate position and allele-pair keys, and variants failing INFO ≥ 0.8 or MAF > 1% where available.
2. Calculate signed Z = beta / SE. Record the largest absolute Z among eligible variants. By default its two-sided normal P must be ≤ 5 × 10⁻⁸ for the **whole window** to proceed. Set `GWAS_SCREEN_P=1` for every window. There is no subsequent P-value filter on SNPs. The source P field remains available in the fit.
3. Retain variants with finite N > 2 and at least 80% of the largest eligible N in the window. Use the median N after LD quality checks for RSS. This limits variation in study coverage within meta-analyses. Effective N and study-level N can still be approximations. The strongest eligible SNP from step 2 must survive both this and the LD checks.
4. Match by position and unordered alleles on the forward strand. Discard duplicate reference keys. Orient each genotype column to the GWAS effect allele before computing **signed** LD. Require reference MAF > 1%, missingness ≤ 5%, nonzero variance and, where known, an absolute difference in effect allele frequency ≤ 0.2. Mean-impute remaining missing calls. At least 100 variants and `GWAS_MIN_LD_FRAC` (default 0.8) of the N-filtered variants must remain.
5. Evaluate the [SuSiE RSS summary-statistic and LD consistency diagnostic](https://stephenslab.github.io/susieR/reference/estimate_s_rss.html). The default maximum null-model estimate of s is `GWAS_MAX_S=0.1`. This is a screening choice. Review its distribution by study and examine sensitivity to the reference panel. When variants outnumber donors the worker uses the smaller donor covariance eigendecomposition and accounts for the zero eigenvalues of the SNP matrix. The test compares that calculation with `susieR::estimate_s_rss`.
6. Fit [SuSiE RSS](https://stephenslab.github.io/susieR/reference/susie_rss.html) with signed Z, LD and median N, up to 10 effects, a fixed residual variance for external LD, 95% credible sets, minimum absolute correlation 0.5, up to 1,000 iterations and seed 1729. Only converged fits with reported credible sets contribute to coloc.

RSS uses a dense LD matrix. Before LD extraction the worker skips windows above `GWAS_MAX_SNPS` (default 10,000) or 100 million donor-by-variant entries. It never truncates a window to the most associated SNPs. Increasing the SNP limit can increase memory quadratically. A single 10,000-square double matrix occupies about 0.8 GB and fits can require several copies.

## Outputs and interpretation

The collector merges `RUN/audit/<trait>/chrN_workerM.csv` into `gwas_audit.csv` and writes `gwas_counts.csv` by trait and status. Inspect these before interpreting variation in the number of coloc tests. The audit includes the strongest eligible SNP, counts at each filter, LD coverage, s, N, warnings and the number of credible sets. Counts after a skipped step can be zero or missing.

| Status | Meaning |
|---|---|
| `ok` | Converged, usable components included in `gwas.csv` |
| `below_screen` | No eligible SNP reached the requested GWAS significance level |
| `no_variants`, `no_eligible_snps`, `too_few_snps` | Insufficient summary statistics in this interval |
| `missing_n`, `too_few_after_n_qc`, `top_missing_after_n_qc` | Sample-size filter failed or removed the strongest eligible SNP |
| `window_too_large` | Resource limit reached |
| `low_ld_coverage`, `top_missing_after_ld_qc`, `ld_inconsistent` | Insufficient matched variants, loss of the strongest SNP or poor agreement between Z and LD |
| `rss_failed`, `not_converged`, `no_gwas_cs` | RSS raised an error, failed to converge or returned no credible set |
| `error` | Worker failure requiring investigation. Collection is blocked |

Each completed fit has a directory `RUN/fits/<trait>/<region_id>/`. The file `gwas_fit.rds` contains the full fit and ordered harmonized variant table. For usable signals, `gwas_bfs.rds` stores the original component indices, unmodified natural-log Bayes factors from `lbf_variable` and alpha for **every analyzed SNP** in each reported component. The worker checks that the log Bayes factors reproduce alpha under the uniform SNP prior. Use the collected `gwas.csv` for downstream comparisons.

For restarts, `result.rds` records the settings, input paths, sizes and modification times, package version and hashes of completed products. Choose a new run for changed inputs or settings.

Excluded windows do not establish absence of sharing. A high LD consistency statistic can reflect small-panel sampling, variant-specific study composition or complex LD. Gene windows can overlap, count the same GWAS signal repeatedly and omit signals beyond their boundaries. Inspect regional evidence and the retained SNP set before interpreting a switch in the top coloc SNP, especially in the MHC or near structural variants.
