# Resume the Midway3 starter after the two failed EBI statistics jobs

The original tasks for Alzheimer’s disease and platelet count failed before producing usable inputs. The Crohn’s statistics, all 22 LD chromosomes, MPRA assays and GTEx results are reusable. The recovery is specific to this three-trait analysis. Keep the original follow-up, R and HTTPS bundles installed.

## Run once

Upload `slider_gwas_resume_midway3.zip` to your Midway3 home directory. This small archive installs the launcher, transfer script, file and block checksums, and the original EBI metadata and report. If large transfers from EBI are a problem, use `slider_gwas_resume_midway3_offline.zip` instead. It includes the same files plus both complete compressed GWAS sources. Use the matching filename in the unzip command.

```bash
cd /project2/mstephens/wdenault/susie_mix
unzip -n "$HOME/slider_gwas_resume_midway3.zip" &&
bash job/slider_gwas_resume.sh submit both
```

Run this one-time status command whenever needed. It reads the current job IDs, including after a change of date. It also shows the most recent transfer messages.

```bash
bash job/slider_gwas_resume.sh status
```

The launcher leaves `starter_v1` unchanged and writes `data/slider_enrichment_coloc/runs/starter_v2/`. Use its `logs/` directory to inspect an error. The two statistics tasks are indexed 1 and 3. Each retries short, invalid or interrupted blocks up to eight times. If a job fails and the queue has cleared, resubmitting the same command rechecks retained blocks and requests only missing or damaged blocks. A complete file that fails validation is preserved and refused. A new source release requires a separate review.

The combined job compares SuSiE 1.0 with both Slider priors, with NPMLE primary. It includes MPRA and the functional annotations of variants that switch first place in coloc. A standalone enrichment job may run concurrently in a separate output directory. Combined mode recomputes enrichment to retain the joint switch annotations. Use `submit coloc` only for a coloc-only analysis without those annotation tables. Confirm that the new verification job succeeded before reading `slider_fit_npmle_unimod/summaries/followup/both/latest_verified.txt`. That file can point to a previous successful run.

## Release discrepancy and validation

The Alzheimer’s study remains [GCST90704646](https://www.ebi.ac.uk/gwas/studies/GCST90704646). The [EBI harmonization report](https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90704001-GCST90705000/GCST90704646/harmonised/GCST90704646.running.log) records a November 24, 2026 run of pipeline v1.1.10. The [metadata](https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90704001-GCST90705000/GCST90704646/harmonised/GCST90704646.h.tsv.gz-meta.yaml) still gives MD5 `6c9c9ce723393daad1d905456fcb84b9`. The current 991,361,510-byte archive downloaded over verified HTTPS on December 18 has MD5 `3cff41be64609381198e5a4ef9bf90c8` and SHA-256 `ec511ae46dd06ad67fe65fd936cbe7a1b079b2199cdbeed5ee87ed5330456241`. These observed digests were computed locally. EBI has not confirmed the updated digest. The exact reason for the metadata discrepancy is unknown.

The entire gzip stream passed integrity checks. Its 19,942,821 data rows match the report including each of the six successful harmonization codes. The original parser retained 18,865,742 biallelic autosomal SNVs before fine-mapping quality filters. The November file has differences in harmonization fields compared with the archived October preview. This is a separately identified input snapshot. Results should be attributed to this snapshot. No claims of identical variant-level results across releases follow from the matching counts.

The [platelet-count study GCST90002402](https://www.ebi.ac.uk/gwas/studies/GCST90002402) uses the GRCh38 harmonized file. Its [metadata](https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90002001-GCST90003000/GCST90002402/harmonised/32888494-GCST90002402-EFO_0004309.h.tsv.gz-meta.yaml) lists MD5 `a26f1ed0a627bfd6ceb76e26a86cf811`. The neighboring md5sum.txt lists a different Build37 source and should not be used to validate this GRCh38 file.

## Reproducibility

The recovery checks the original manifests and its own SHA-256 manifest. It checks the existing Crohn’s disease inputs and all 22 cached LD panels using the original code and receipts. It does not re-download or refit those inputs. Both failed archives are independently pinned in `releases.json` with file sizes, SHA-256 per 8 MiB block, whole-file SHA-256 and MD5, as well as the original registry MD5. The AD exception in the recovery script is limited to that exact independently validated file and accession. For every other source the original registry digest is required. No original analysis files or manifests are edited.

Partial files stay in the dedicated raw folder until validation succeeds. The complete compressed sources retain their original names and bytes under `data/slider_enrichment_coloc/raw/gwas/<trait>/`. The recovery records a receipt including both observed and metadata digests. It uses the original parser to create chromosome files, then the original R workers for all 66 GWAS fits and collection. The original combined launcher submits the downstream analysis with a dependency on successful collection. R loads the validated library from `environment/gwas_R42/library.path`. HTTPS uses the RCC system CA bundle.

For local testing, run `python -B script/analysis_slider_npmle_unimod/gwas_resume/test_recover.py` and `bash script/analysis_slider_npmle_unimod/gwas_resume/test_job.sh` from the project root. The tests use synthetic transfers and Slurm commands. Rebuild with `python -B script/analysis_slider_npmle_unimod/gwas_resume/build.py`. Include `--offline` when the two full raw files are available under the default data root.
