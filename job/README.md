# Launchers

Run jobs from the original project root. Use the original physical script names below for historical jobs. The new subfolders group related sources for browsing. Some scripts compute the root from the location of the launcher. Executing a navigation link can give an incorrect root.

| Purpose | Entry point |
|---|---|
| Additive scan | `job/test` and `job/test1` use the generated scripts under `script/scan_job`. Check the original environment first. |
| MIX EM | `job/em_susie_mix` advances the chain. `job/em_susie_mix_array` runs a prepared round. See the [round 018 replay procedure](../script/maintenance/EM_HISTORY.md). |
| Discrete Slider EM | `job/em_susie_slide_prior` and `job/em_susie_slide_prior_array`, plus `job/resume_slide_prior_em` and `job/recover_slide_prior_em` for interrupted work. |
| Other EM attempts | `job/em/{output,experiments,workflows}` indexes the original deployment directories present on this machine. Read each version's manifest, settings and launcher together. See the EM guide for online, informed, smooth and frozen variants. |
| Fixed NPMLE and unimodal | `slider_fit_npmle_unimod/run.sh` and `slider_fit_npmle_unimod/runtime/scan` describe the deployed scan. Earlier submission and migration scripts remain in `job/`. |
| Enrichment and GWAS | Use `job/slider_followup.sh`, `job/slider_enrichment_report.sh` or the corresponding original `job/slider_gwas*.sh` from the project root. |
| Simulations | `job/run_simulation*` for the earlier benchmark. Use the separate `delta_mix_snp/run.R` release for the paired study. |

## Paired simulation and four-method enrichment with segmental duplications

Use the [joint study commands and local follow-up instructions](RCC_STUDIES.md) for the deployed `rcc_segdup` release. The joint launcher includes the SNP-level MIX summary, unmasked enrichment and masked enrichment. Submit it once per stage. Skip the older separate launchers below for that run.

## Follow-up to the four-method enrichment

See the [collapsed-MIX colocalization and stratified enrichment workflow](../script/enrichment/stratified/README.md). It needs the full four-method enrichment report and its worker caches. Simulation jobs are independent.

## Earlier SNP-level MIX iteration 018 launchers

For the four-model comparison on the reviewed RCC tree, use the [updated release](../script/maintenance/RCC_UPDATE.md) and `bash enrich_mix18/run.sh pilot`. The commands below are the standalone two-model study. Only one new MIX pass is needed for the four-model study.

```bash
cd /project2/mstephens/wdenault/susie_mix
bash job/generate_summary/mix18.sh pilot
```

Check the pilot log under `summary/susie_mix/iteration_018_snp/logs/`. It should report a paired gene and retained MIX set. The job uses the verified pooled BED annotations when the existing enrichment pointer is present. Set `MIX_SNP_TRACK=verified_bed` explicitly to require all three tracks. Set `MIX_SNP_TRACK=""` to run without enrichment or give the path to a named binary RDS vector. Keep this setting fixed during a run.

```bash
bash job/generate_summary/mix18.sh full
```

This submits an array with 32 tasks and a maximum of eight at once, then a dependent report. Adjust `MIX_WORKERS`, `MIX_PARALLEL` and `MIX_ACCOUNT` if necessary. After the workers have stopped, the same command resumes missing chunks. The GTEx genotypes, original additive files and weighted MIX 018 files must be present. This analysis reads the saved models without refitting. Results are keyed by the source and input checksums. Look for `tables/purity_counts.csv`, `overlaps.csv`, `members.csv` and, with annotations, `pip_profile.csv`. The small profiles are also exported to `enrichment/<model>/<type>/<key>/`. Details are in the [MIX analysis guide](../script/generate_summary/susie_mix/README.md).
