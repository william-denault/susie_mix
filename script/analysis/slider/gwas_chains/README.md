# Offline UCSC liftOver import for the Slider GWAS run

Use this small repair with the installed 47-trait bundle. In wave `232ec8715fe1`, jobs `66209296_2`, `_3` and `_4` failed on the HTTPS request for the hg19 chain inside `prepare_gwas_stats.py`. Their study archives had already passed the original-file checks. A bare chain file, including one from the enrichment ZIP, still triggers a fetch when the corresponding JSON receipt is absent.

From the existing Midway3 project run the following once, even if fine-mapping is still active.

```bash
cd /project2/mstephens/wdenault/susie_mix
unzip -n "$HOME/slider_gwas_chains_rcc_v1.zip"
bash job/enrichment/slider_gwas_chains.sh
bash job/enrichment/slider_gwas_coloc.sh status core47
```

Look for two PASS lines. The installer uses the deployed GWAS engine's file locks and import function and then reopens both files with downloads disabled. It preserves existing verified originals and receipts. If files conflict, inspect the discrepancy before proceeding. The default destination is `data/slider_enrichment_coloc/raw/chains`. Use the same `FU_INPUT` override as the GWAS run if you selected another root. No network access or Slurm submission is needed for the import. No changes are made to the existing scripts, frozen plans, fit settings or certificate configuration.

The first failed tasks will not automatically rerun. Wait until the run has no active or pending jobs, then use the existing run ID to retry unfinished traits. Check the status for any remaining errors.

```bash
SCALE_RUN=core47_v1 bash job/enrichment/slider_gwas_coloc.sh resume core47
SCALE_RUN=core47_v1 bash job/enrichment/slider_gwas_coloc.sh status core47
```

Pan-UKB uses the same hg19 cache under the selected input root. If its status shows incomplete traits due to this error, resume that panel after its own queue drains, using its original run ID.

## Sources and verification

The original public UCSC files are stored byte-for-byte under `source/` in the repair ZIP. See UCSC's source directories and terms of use for the [hg19 chain](https://hgdownload.soe.ucsc.edu/goldenPath/hg19/liftOver/) and the [hg18 chain](https://hgdownload.soe.ucsc.edu/goldenPath/hg18/liftOver/). The files are supplied here for the project's noncommercial academic research. The MD5 values match UCSC's `md5sum.txt` for each source directory. The installer also checks the pinned SHA-256 values. The frozen core47 registry uses hg19 for 15 studies, hg18 for birth length and GRCh38 directly for the other 31 studies.

| File | UCSC MD5 |
| --- | --- |
| hg19ToHg38.over.chain.gz | b98bdc3f4942e6b0f8b55fd830edc206 |
| hg18ToHg38.over.chain.gz | cb4ba08996a10b0ded40fae00987d1c8 |

For a fresh build from the original compressed files in the local data directory, run `python -B script/analysis/slider/gwas_chains/build.py NEW_ZIP_PATH` from the source project. After extracting both bundles the offline regression is `python3 -B script/analysis/slider/gwas_chains/test_install.py`. It uses isolated temporary directories.
