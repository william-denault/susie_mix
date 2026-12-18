# Public LD for European ancestry GWAS

The [PLINK 2 resource page](https://www.cog-genomics.org/plink/2.0/resources) distributes the [NYGC high-coverage 1000 Genomes panel](https://doi.org/10.1016/j.cell.2022.08.004) in PLINK format. This job uses the 22 autosomes of the 3,202-person GRCh38 release dated 2022-04-22. It pairs each PGEN with its original-ID, INFO-stripped PVAR.

The job selects `SuperPop=EUR` in `hg38_corrected.psam` and removes donors on PLINK's list of 629 exclusions for first- and second-degree relatives (KING cutoff 0.0884). The remaining **525 donors** comprise 121 CEU, 99 FIN, 91 GBR, 107 IBS and 107 TSI. It verifies SHA-256 digests of both metadata files and the sorted donor IDs, checks for retained parent–child pairs and checks every FAM against this set. `derived/ld/EUR.keep` gives the exact donors.

This small external panel is a fallback. Prefer in-study LD or a larger closely matched reference where available. Check sensitivity to LD mismatch before interpreting changes in the top colocalizing SNP, especially for rare alleles, the MHC and structurally complex regions. The panel represents biallelic SNVs only.

## Staging on RCC

Run from the script directory with Python 3.9+ and a recent PLINK 2. Set `ROOT` to the dedicated data directory. A single chromosome can be staged on a network-enabled node and processed offline.

```bash
python3 prepare_gwas_ld.py --root "$ROOT" --chrom 1 --download-only
python3 prepare_gwas_ld.py --root "$ROOT" --chrom 1 --offline --plink plink2
```

Omit both mode flags to download and process in one call. All 22 autosomes total 3.50 GB of compressed archives. Allow extra disk for each temporary decompressed PGEN and the permanent BED/BIM/FAM files. PLINK uses one thread and a 4 GiB workspace per chromosome.

* `raw/ld/` preserves the original downloads and adjacent JSON receipts with URL, size, UTC time, origin and SHA-256. The first download checks archive size and Zstandard signature, then records its local digest. Subsequent runs verify that digest. For offline staging elsewhere, transfer this directory including receipts.
* `derived/ld/chr1.{bed,bim,fam,log}` contains the filtered panel and PLINK log. PLINK keeps polymorphic A/C/G/T biallelic SNVs, assigns `CHR:POS:REF:ALT` IDs and drops duplicated IDs. The job validates chromosome, coordinate order, allele keys, donors and BED layout before publishing `chr1.READY` with counts, command and hashes.
* Concurrent jobs lock shared metadata and individual chromosome outputs. Inconsistent cached files stop the job. Use a fresh root for a different release.
