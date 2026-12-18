# GWAS source files and chromosome tables

The GWAS downloader uses Python 3.9 or later and its standard library. It reads the existing study registries in `script/analysis/coloc_gwas_sources.json` and `script/analysis/coloc_biomarker_sources.json`. The ZIP ships isolated copies under `script/analysis_slider_npmle_unimod/gwas_support/`. Each invocation handles one trait and can run independently of eQTL fits or existing GWAS SuSiE results.

The examples below use `$DATA` for the dedicated data directory shared with the fine-mapping jobs. Use the same directory on the transfer node and the compute nodes.

```bash
script=script/analysis_slider_npmle_unimod/prepare_gwas_stats.py
python3 "$script" --list
python3 "$script" --root "$DATA" --trait crohn
```

For compute nodes without outbound network access, use a machine with internet access to stage originals first. The following two commands illustrate preparation in separate steps.

```bash
python3 "$script" --root "$DATA" --trait ad --download-only
python3 "$script" --root "$DATA" --trait ad
```

For an existing download use `--original /path/to/the/original.tsv.gz`. For a GRCh36 or GRCh37 release, `--chain /path/to/hg19ToHg38.over.chain.gz` supplies an existing chain. Use the hg18 chain for GRCh36. The script keeps an unmodified copy of supplied files alongside receipts. The optional T2D source requires an [authorized consortium archive](https://diagram-consortium.org/downloads.html) supplied via `--original`. The program does not accept terms on your behalf. Fetal birth weight and trans-ancestry pubertal growth are excluded from this EUR SuSiE RSS workflow per the source registry. See each release's terms and scientific documentation before use.

## Data layout

| Path under the data directory | Contents |
|---|---|
| `raw/gwas/<trait>/` | Original archive or text file and a receipt with URL, filename, retrieval or import time, size, MD5 and SHA-256 |
| `raw/chains/` | Original UCSC chains and receipts for older builds, shared by traits |
| `derived/gwas/<trait>/chr1.tsv` through `chr22.tsv` | Full autosomal GRCh38 summary statistics, one-based positions, no significance threshold |
| `derived/gwas/<trait>/metadata.json` | Source registry record, file receipts, the original header, exclusion counts, chromosome totals and hashes, and code hashes |
| `derived/gwas/<trait>/READY` | SHA-256 of the completed metadata file |

The files in `raw/` preserve the source bytes. Existing receipts and source files are checked before reuse, including the release MD5 where available. For releases lacking a published checksum, the hashes identify the first local snapshot. The downloader cannot establish that an unversioned upstream file was unchanged before that download. Separate jobs use file locks on RCC when fetching the same release or chain. Interrupted transfers restart. The harmonized directory is published as a unit only after every autosome has usable data. A repeat run verifies all chromosome hashes and rejects changed inputs. Use a separate root for different releases.

## Scope and QC

Use `--list` to see the 47 automatic EUR trait IDs. Three example inputs are [Crohn disease](https://www.ebi.ac.uk/gwas/studies/GCST004132), [Alzheimer disease](https://www.ebi.ac.uk/gwas/studies/GCST90704646) and [platelet count](https://www.ebi.ac.uk/gwas/studies/GCST90002402). Their compressed originals total approximately 2.78 GB. Allow additional storage for the uncompressed tables, LD reference, fits and temporary files. Other sources can be considerably larger.

The conversion keeps biallelic autosomal SNVs with finite beta, positive finite standard error and usable N. It uses the harmonized allele and effect columns together where supplied. Single bases that lift ambiguously or fail to map are discarded. Reverse mappings complement both alleles. A study-level N is used only when the frozen source specifies no per-site field. For example, the Alzheimer release uses per-site effective N, while Crohn disease and platelet count use study-level approximations. Interpret results accordingly. The procedure never chooses a GWAS variant by eQTL model, PIP or association strength. Downstream fine-mapping handles duplicate keys, strand ambiguity, LD and trait-specific quality checks.

The standard columns are `chromosome, position, effect_allele, other_allele, beta, se, p, n, eaf, log_bf, info` with tabs between fields and `NA` for missing values. At this stage `log_bf` is empty because the following SuSiE RSS stage calculates signal-specific Bayes factors.
