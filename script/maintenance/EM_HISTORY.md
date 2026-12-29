# GTEx scan provenance and EM replay

Paths below are the **original paths** under `/project2/mstephens/wdenault/susie_mix`. Several jobs resolve these names directly. Keep them accessible when reorganizing. This guide compares local sources with the 22 December 2026 RCC inventory. The review ZIP provides directory counts, script hashes and metadata filenames. It does not contain the gene files, receipt contents or iteration ledger values.

## Which scan to use

| Analysis | Raw fit location on RCC | Evidence available locally |
|---|---|---|
| Original SuSiE 1.0 | `results/GENE.rds`, tissue field `susie_add` | `descriptive_results/` and analysis scripts. The original file also supplies `susie_mix` for the first MIX update. |
| SuSiE-MIX EM 018 | `results_em/iteration_018/results/GENE.rds`, tissue field `weighted_fit_mix` | Round 018 manifest, priors, source audit, component counts, job IDs, chunk receipts and `descriptive_results/`. The local `results_em/prior_history.csv` stops at 004. |
| Slider NPMLE | `slider_fit_npmle_unimod/current/npmle/iteration_001/results/gene_NNNNNN.rds` | `slider_fit_npmle_unimod/summaries/npmle/`, including `vs_susie1.0/`. |
| Slider unimodal | `slider_fit_npmle_unimod/current/unimodal/iteration_001/results/gene_NNNNNN.rds` | Same summary layout under `summaries/unimodal/`. |
| Slider smooth + uniform | `results_slide_prior_smooth_em_2026-11-19/iteration_001/results/` | `summary_slider_em/iteration_001/delta_file_audit.csv` lists 18,050 included files. The 80% smooth + 20% uniform blend initialized the run. Individual genes can have different fitted priors. |
| Earlier Slider minibatch EM | `results_slide_prior_em/iteration_025/results/` is the comparison used by `script/analysis_slider_em/09_compare_prior_sensitivity.R` | Local `iteration_summary.csv` records 024 complete, 025 running at 42/61 updates, 026–030 planned. Only 000 has a local iteration directory. **Confirm the last complete round on RCC** against receipts, gene manifest and all committed minibatches before marking any round final. |

None of the six raw per-gene fit directories was populated in the local snapshot. Preserve numeric file-to-gene maps alongside indexed checkpoints. Keep the `current/fit_audit.csv` index, actual per-fit settings, `source_run_id`, frozen priors and source runs for reused fits. The deployed `slider_fit_npmle_unimod/runtime/scan/settings.R` describes the current paths. Its training source is `summary_slider_em/frozen_cs_refit/run_20261204_093837_ZYpes8/`.

## RCC evidence and retention priorities

Source tables are `directories.csv`, `markers.csv` and `scripts.csv` from the synced `inventory/rcc/review.zip`. The scan ended at 11:40 UTC on 22 December 2026. Logical size includes every filename. Actual storage savings depend on the filesystem. The [scan registry](../../results/README.md) lists the six fit counts.

| Tree | Logical GiB | Keep accessible |
|---|---:|---|
| `slider_fit_npmle_unimod/` | 3,714.94 | Keep `current/`, `runtime/`, `summaries/`, `maintenance/consolidation_20261209/` and `archive/initial_scan/` together. The latter contains 935 result files per prior. Reuse and migration records bind them to the consolidated run. |
| `results_slide_prior_smooth_em_2026-11-19/` | 3,710.76 | Keep 000 and 001, the root model, configuration, cache pointer, scheduling code, update histories and patch directories. |
| `results_slide_prior_em/` | 1,923.44 | Preserve 025 with all batches, the partial 026 and the receipt, scheduler and sufficient-statistic history of older rounds. |
| `results/` | 810.16 | Retain the original baseline and initial MIX objects at their existing gene filenames. |
| `results_em/` | 732.96 | Keep 017 for initialization and 018 for analysis. Preserve all iteration manifests, prior histories, launcher records and timings. |
| `results_slide_prior_informed_em/` | 313.00 | Separate experiment. Keep `iteration_000/` and `archive/fixed_initialization_online_zero_2026-11-17/` distinct, with 2,100 and 881 result entries respectively. |

**Online EM.** RCC has 61 batch directories for 025. Each contains `manifest.csv`, `priors.csv`, `prior_after.csv`, `audit.csv` and `history.csv`. The batch directories total 19,158 attempt files and 18,263 files in each of `success/`, `summaries/` and `receipts/`. Counts alone cannot distinguish successful retries from duplicated work. Round 026 has two batch directories and 600 receipts. Only the first batch has a recorded post-update prior, audit and history. This supersedes the local picture of 025 at 42 updates. Preserve the partial pass for reviewer questions about runtime.

The following read-only check uses the cluster ledger, gene filenames and batch commits. It checks structural completeness and avoids loading thousands of fitted objects. If anything fails, keep both rounds and inspect the discrepancy before selecting the final round.

```bash
Rscript --vanilla - <<'R'
root <- "results_slide_prior_em"
ledger <- read.csv(file.path(root, "iteration_summary.csv"))
print(subset(ledger, iteration >= 24))
done <- subset(ledger, status == "completed" & completed == TRUE)
pass <- subset(done, iteration == 25)
stopifnot(nrow(pass) == 1L, max(done$iteration) == 25L,
          pass$updates_completed == pass$updates_planned, pass$updates_planned == 61L)
d <- file.path(root, "iteration_025")
genes <- read.csv(file.path(d, "manifest.csv"), colClasses = "character", na.strings = "")$gene
stopifnot(length(genes) == 18263L, !anyNA(genes), !anyDuplicated(genes),
          setequal(paste0(genes, ".rds"), list.files(file.path(d, "results"))))
batches <- file.path(d, "batches", sprintf("batch_%02d", 1:61))
stopifnot(all(file.exists(file.path(batches, "commit.rds"))))
ids <- unlist(lapply(batches, function(b) {
    x <- read.csv(file.path(b, "manifest.csv"), colClasses = "character", na.strings = "")$gene
    stopifnot(setequal(paste0(x, ".json"), list.files(file.path(b, "receipts"))),
              setequal(paste0(x, ".csv"), list.files(file.path(b, "success"))))
    x
}), use.names = FALSE)
stopifnot(!anyDuplicated(ids), setequal(ids, genes))
message("Round 025 ledger, commits, batch membership and filenames agree.")
R
```

**Smooth start.** The 001 results directory has 18,101 files, compared with 18,263 planned genes. Its completion directory has 18,051 files. The local `delta_file_audit.csv` included 18,050 genes. The deployment's `stop001_2026-11-26` plan targeted a final learned prior. The review's metadata index lists `iteration_001/latest_priors.csv` and `iteration_001/prior_history.csv`, but lacks the planned `iteration_001/completed_results_manifest.csv` and `iteration_001/learned_priors.csv`. Check the actual `DONE.json`, end-prior export and gene receipts before claiming completion. For existing results report the analyzed subset and preserve each gene's bound prior. Both 002 and 003 directories are empty.

**Fixed priors.** The review lists `SCAN_COMPLETE.rds`, `REUSE_COMPLETE.rds`, `MIGRATION_COMPLETE.rds`, `manifest.rds`, `fit_audit.csv` and `reuse_audit.csv` under `current/`. Use exactly the indices in the manifest and count tissue statuses in the audit. The configured design expects 18,263 genes × 27 tissues × 2 priors = 986,202 audit rows including failures and exclusions. The NPMLE and unimodal fit directories have five and four extra entries respectively relative to that gene count. Inspect names before drawing conclusions. The initial scan and subsequent reused fits can have different controls. The frozen prior source retains `REFIT_COMPLETE.txt` and `refitted_priors.csv`.

**Dependencies beyond fit directories.** Preserve `workflows/slider_online_015_025/` with `state.rds`, `model.rds`, frozen `stages.csv`, plan, code, repairs, tasks and logs. The deployed code checks `slider_inplace_runtime_2026-10-29/`. Keep `initialization_attempt/`, `experiments/slider_l1_initialization/run_susie_2026-11-19/environment/r_library/` and the installed `workflows/` variants. The fixed-prior engine also uses the smooth run's `CACHE_ROOT`, `model.rds` and the saved manifest's cache location. Check that the cache's `inputs/READY.rds`, `inputs/genes.csv` and indexed gene files remain readable with original sizes and times. A project inventory cannot certify a cache or library outside the project.

**Archive candidates.** Once independent copies and restore tests exist, consider colder storage for the informed-start experiment, its archived predecessor and MIX 001, 015 and 016. Keep original paths resolvable for past jobs. MIX 002–014 already have at most two files per result directory and online Slider 000–024 have empty result directories. Their histories may be the only surviving evidence for those fits. Package their metadata before consolidating small files. Never infer that a directory is expendable because it has zero raw fits.

**Source versions.** The inventory hashes match the laptop for the 13 deployed fixed-prior scan scripts, the five MIX summary helpers, both MIX job launchers and all ten deployed `stop001_2026-11-26/code/` scripts. Preserve the cluster version of `job/slider_gwas.sh`, which differs locally, and the two RCC launchers `job/submit_slider_plot_recovery.sh` and `job/submit_slider_selection.sh` missing at those local paths. A project-wide overwrite could replace active code.

## Replaying MIX round 018

`results_em/iteration_018/priors.csv` passed `em_validate_priors()` locally. Use its 27 tissue rows (`pi_add`, `pi_rec`, `pi_dom`) estimated from round 017 active component alphas. The worker also reads each **round 017** `weighted_fit_mix` for initialization. Priors alone cannot reproduce the run. With missing source fits, recover 017 or regenerate the chain from the baseline in a separate project tree.

The archived 298 chunk CSVs matched all 18,468 genes in manifest order. Of these, 17,617 finished and 851 were recorded as gene errors. The 298 RDS `.done` receipts sum to **445.45 task-hours** over **8 h 54 min 52 s** from first start to last finish. This measures MIX round 018 only. Queue time and actual CPU usage require Slurm accounting.

The following example checks the source filenames and stages a separate replay. Run from the original project root on RCC with GTEx v8 and PLINK2 under `/project2/mstephens/gtex`, R 4.2.0, `susieR`, `data.table` and `matrixStats`. Match historical package versions and verify the partition (`broadwl` in the archived job) before submission.

```bash
set -euo pipefail
module load R/4.2.0
root=$(pwd -P)
src="$root/results_em/iteration_018"
Rscript --vanilla - <<'R'
source("script/scan_tissue_attempt/em_utils.R")
p <- read.csv("results_em/iteration_018/priors.csv")
m <- read.csv("results_em/iteration_018/manifest.csv")
em_validate_priors(p)
stopifnot(nrow(p) == 27, all(p$iteration == 18), all(p$source_iteration == 17),
          all(p$source_fit == "weighted_fit_mix"), nrow(m) == 18468,
          !anyDuplicated(m$gene), identical(sort(unique(m$chunk)), 1:298))
invisible(em_check_result_files("results_em/iteration_017/results", m))
R
dest=$(mktemp -d "$root/mix018_replay.XXXXXXXX")
mkdir "$dest"/{results,completed,logs,temp_plink}
cp "$src"/{manifest.csv,priors.csv} "$dest/"
printf 'Replay destination %s\n' "$dest"
```

Only after checking the source archive, submit from the same shell. This launches 298 tasks. A fresh destination matters because existing completion markers skip entire chunks.

```bash
sbatch --parsable --array=1-298 \
  --output="$dest/logs/mix_%A_%a.out" --error="$dest/logs/mix_%A_%a.err" \
  "$root/job/em_susie_mix_array" "$root" "$dest" | tee "$dest/array_job_ids.txt"
```

`job/em_susie_mix_array` calls `script/scan_tissue_attempt/run_em_chunk.R`, which loads `em_utils.R` and `workhorse_em.R`. Keep `get_gene_annotations.R` and `workhorse_utils.R` with them. The standard `job/em_susie_mix` calls `prepare_em_iteration.R` to **advance** the chain. Its numeric argument counts new iterations. Use `resume` only for an interrupted latest round once workers stop. See `job/README_em.md`.

For summaries of the **original** round, use the complete RCC history, matching baseline files and the original round 018 results. These commands write into that round's summary and descriptive folders, so preserve any previous versions first.

```bash
Rscript --vanilla script/analysis/generate_summary_results_em.R "$root" 18
Rscript --vanilla script/analysis/descriptive_results_em.R "$root" 18
```

## Other original entry points

| Workflow | Jobs and supporting code |
|---|---|
| Baseline | `job/test` selects 10 chunks and `job/test1` selects 298. Both call zero-padded `script/scan_job/run_chunk_NNN.R` and `script/scan_tissue_attempt/workhorse.R`. RCC has 298 files under `data/temp_index/`, versus 185 lists locally. Preserve the RCC chunk lists and check their gene identities before any replay. Drivers write directly to the historical `results/` path. `job/generate_results` runs the baseline summary. |
| Discrete Slider EM | `job/em_susie_slide_prior`, `job/em_susie_slide_prior_array`, `prepare_slide_prior_em_iteration.R` and `run_slide_prior_em_chunk.R` under `script/scan_tissue_attempt/`. Keep `job/README_slide_prior*.md` and the recovery, resume and parallel workers. `results_slide/` belongs to a separate continuous-prior scan. |
| Online and alternative schedules | Keep `recovery/slider_minibatch/`, `slider_online_014/`, `slider_online_015/` and their dated patches under `recovery/`, plus corresponding `output/` deployments. Historical upgrade, quota and cleanup scripts assume specific live state. Follow each deployment's README and saved controller state before any restart. |
| Informed-start experiment | `script/informed_em/start.sh`, `controller_job`, `worker_job` and `workflows/slider_prior_informed_em/` on RCC. Local `results_slide_prior_informed_em/` contains pilots and an initialization in progress. |
| Smooth start | Local sources live under `experiments/slider_smooth_prior_em/`. RCC stores deployed code, jobs, continuous, inner100 and finish patches directly under `results_slide_prior_smooth_em_2026-11-19/`. The `stop001_2026-11-26/` plan superseded `final002_2026-11-26/`. Use `job/summarize_slider_em_001` and `job/summarize_slider_agreement_001` for summaries. |
| Frozen prior estimation and fixed scans | `job/submit_frozen_slider_cs.sh` and `job/refit_frozen_slider_cs`, then `slider_fit_npmle_unimod/run.sh` with its frozen `runtime/`. Preserve earlier `job/*slider_npmle_unimod*` releases, matching analysis scripts and the migration record in `runtime/scan/migrate.R`. |
| Enrichment | `job/slider_followup.sh` and `job/slider_enrichment_report.sh` use `script/analysis_slider_npmle_unimod/`. Preserve `slider_fit_npmle_unimod/summaries/followup/{enrichment,both}/latest_verified.txt` and the referenced run directories, both `all_reported/` and `purity_gt_0.5/`, settings, input hashes and tracks. The report job targets `summaries/enrichment_report/` under the same scan root. |

## Evidence to retain for EM speed

Run `python3 script/maintenance/archive_em.py --root . --max-mib 128 --out archive/em/metadata_rcc.zip` before moving files. Use a fresh target for each snapshot. The RCC `current/fit_audit.csv` is 128,242,750 bytes and exceeds both the default 32 MiB and the previous 64 MiB example. The archive includes selected EM metadata, job sources, logs and receipts. Its `manifest.csv` records original paths, byte counts, modification times and SHA-256 digests. Inspect `indexed_only.csv` and compare the manifest with the full source inventory. In particular verify retention of `commit.rds`, `input.rds`, `running_counts_per_gene.rds`, workflow state, raw receipts and original archived branches. Preserve any missing material separately. Keep snapshots private because logs can include internal paths and identifiers. Preserve all original fits separately.

Archive each run with its manifest, initialization, grid, tissue priors, sufficient statistics, prior histories, iteration summaries, batch updates, controller state, job IDs, worker logs, receipts and source audit. Retain matching code, package versions and launch commands. Keep any warm-start predecessor and resolve links to scratch storage before retiring old files. Record missing checkpoints explicitly.

For each job ID, save `sacct -j JOBID --parsable2 --format=JobIDRaw,State,Submit,Start,End,ElapsedRaw,AllocCPUS,TotalCPU,MaxRSS,ExitCode` while accounting is available. Separate queue wait, elapsed run span, summed task-hours and CPU time. Count retries separately and avoid double counting array tasks and their job steps. Report the prior change per completed update alongside runtime, using separate curves for different EM schedules.
