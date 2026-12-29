# Recover GTEx enrichment and colocalization

This is a recovery for array 65717572 and its cancelled dependants. The completed simulation and its 224,000 fits stay untouched. Keep the deployed enrich_segdup and mix18_followup folders, original Slurm logs, 100 original checkpoints, original scans and verified follow-up archives in place.

## Run from the RCC project root

```bash
cd /project2/mstephens/wdenault/susie_mix
unzip -n mix18_recover.zip
bash mix18_recover/run.sh start
bash mix18_recover/run.sh status
```

Start checks the immutable releases and the original input signature before submitting any work. Use `bash mix18_recover/run.sh preflight` for these checks alone. The follow-up preflight can say that it is waiting for the new parent report. This is expected. The launcher schedules the new follow-up with a dependency on that report. Do not also run the original studies, enrichment or follow-up launchers. Status reads the recovery pointer, job IDs, logs, checkpoints and ZIP indices. The original job IDs in older copies of check_progress.py refer to the failed attempt.

The job sequence is mx18audit, then the mx18 workers, then mx18report, then the stratified enrichment and colocalization workflow. Each stage requires its predecessor to succeed. The 64 worker slots keep the original assignment and skip available chunks. At most four workers run at once.

## Eligibility and safeguards

The original summarizer attempted to join the additive and MIX fits for every gene before checking whether it had any eligible pairs. The verified paired archive and the round 018 completion records give the following eligibility groups.

| Group | Genes | Eligible gene–tissue pairs |
|---|---:|---:|
| Eligible | 14,802 | 398,256 |
| Recorded MIX gene error | 851 | 0 |
| Archived additive error pattern, including DDX46 | 2,802 | 0 |
| No additive tissue fits | 12 | 0 |
| ENY2, discordant samples and predictor maps | 1 | 0 |

The audit reads all 64 worker logs, checks the archived paired support and MIX ledger, inspects the additive error or empty records on RCC and checks the ENY2 failure against the unchanged join function. ENY2 had sample mismatches in all 20 tissues with additive data. The audit fails on any unexpected error. Ineligible genes retain exclusion rows and never enter as observations with zero credible sets.

The audit separately checks the original 100 checkpoint signatures, manifest order, gene–tissue identities, sample sizes and SNP counts. It writes their original result tables under a separate recovery key with parent provenance. Existing RDS files are never edited. New workers apply the eligibility gate before the original fit join. The same checks run on new chunks and the final combined results. An unexpected mismatch in an eligible gene stops recovery. The cohort target is 398,256 paired regions with 838,081,571 tested SNP occurrences. All model fits, CS rules, duplication masks and enrichment calculations use the deployed routines.

## Monitoring and outputs

```bash
base=enrichment/comparison/mix18_segdup
key=$(cat "$base/recovery_key.txt")
cat "$base/$key/recovery_jobs.tsv"
cat "$base/$key/recovery/worker_failures.csv"
follow=enrichment/comparison/mix18_followup/$key
id=$(cat "$follow/latest.txt")
ls -lh "$base/$key/review.zip" "$follow/$id/review.zip"
ls "summary/susie_mix/iteration_018_snp/$key/tables"
```

Sync both ZIPs under their respective directories and the MIX tables for detailed CS overlaps. The first ZIP includes gene_eligibility.csv, worker_failures.csv and checkpoint_sources.csv. The full record diagnostics stay on RCC under the recovery folder. The simulation summary is already available separately at `output/slider_small_delta/paired_snp_full/summary/`.

If any stage fails, inspect the first failing log with status. Dependent cancellations can follow a single error. Do not repeat start. After resolving the cause and checking that jobs have stopped, `bash mix18_recover/run.sh retry` uses the same key, verifies completed work and submits the remaining stages. A successful parent report permits a follow-up-only retry.

## Provenance and local tests

The original key is `775a3f3063e2bd32a134ce74390bf8ff`. The new key includes the original stamp plus checksums for the recovery driver, eligibility functions and launcher. The builder requires the exact frozen driver and deployment manifests. See `script/enrichment/mix18/recovery/build.py`, `job/enrichment/mix18_recover.sh` and `job/maintenance/check_progress.py`. From the local root, run `Rscript --vanilla script/enrichment/mix18/recovery/test_recovery.R` using the archived comparison and synthetic RCC checkpoint payloads. The launcher test `python3 job/enrichment/test_mix18_recover.py` uses mocked Slurm commands. Neither test submits cluster jobs.
