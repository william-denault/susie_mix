# Matched simulations and GTEx enrichment after cleanup

## Recovery for 65717572

The simulation report 65717571 completed successfully. The enrichment array encountered additive error records including DDX46 and the incompatible ENY2 predictor maps. For that submission, use the [recovery workflow](../script/enrichment/mix18/recovery/README.md). The older launch commands below reproduce the original launch and would encounter the same errors.

```bash
cd /project2/mstephens/wdenault/susie_mix
unzip -n mix18_recover.zip
bash mix18_recover/run.sh start
bash mix18_recover/run.sh status
```

The recovery launcher queues the eligibility audit, missing enrichment chunks, the report and the follow-up with success dependencies. It records a new key in `enrichment/comparison/mix18_segdup/recovery_key.txt`. For recovery outputs substitute this key for the previous key below. Use `bash mix18_recover/run.sh status` to monitor the new jobs. The latest local monitor also recognizes the recovery key automatically.

## Original submission

These commands use the existing `rcc_segdup`, `delta_mix_snp` and `enrich_segdup` installation. No new upload, extraction or layout changes are needed. Do not run cleanup, parking or source synchronization while jobs are in the queue. The commands below assume the default output folders.

## RCC pilots

Submit once. The joint launcher loads its own modules and runs both preflights.

```bash
cd /project2/mstephens/wdenault/susie_mix
bash rcc_segdup/studies.sh pilot
```

The launcher returns after submission. Check the new report and pilot logs once those jobs finish. If multiple attempts exist, use the IDs printed at submission.

```bash
squeue -u "$USER"
tail -n 15 output/slider_small_delta/paired_snp_pilot/report_*.log
tail -n 15 enrichment/comparison/mix18_segdup/logs/mx18pilot_*.log
```

Look for `Results in` pointing to the pilot summary and `Pilot passed for` in the enrichment log. A worker finishing alone does not confirm a successful report.

## RCC full run

After both pilots succeed, run the following once. The full command does not enforce a pilot dependency. Do not also run the standalone enrichment launcher or submit a second MIX summary.

```bash
cd /project2/mstephens/wdenault/susie_mix
bash rcc_segdup/studies.sh full
```

The paired simulation plans 400 GTEx LD replicates, 56,000 phenotypes and 224,000 fits. The four arms are additive SuSiE, fixed-prior MIX, uniform Slider and NPMLE Slider. Kidney is excluded from the NPMLE pool. Two summaries of the same MIX fit compare forming credible sets before versus after collapsing coding probabilities to each SNP within each single effect.

The GTEx comparison uses additive SuSiE, the learned iteration-18 MIX fit collapsed by SNP, NPMLE Slider and unimodal Slider. It processes both the original and segmental-duplication-excluded analyses in a single pass. It includes credible-set counts over purity thresholds, lead and region exclusions, PIP and credible-set enrichment for DNase and phastCons, and MPRA in blood and liver. The primary mask drops sets containing any duplicated SNP. PIP analysis removes individual duplicated SNPs from both the numerator and background.

## Monitoring and transfer

For the full submission with job IDs 65717570–65717573, copy [check_progress.py](maintenance/check_progress.py) to the RCC project root. It requires Python 3.6 or newer and only the standard library. It never submits, cancels or changes a job.

```bash
cd /project2/mstephens/wdenault/susie_mix
python3 check_progress.py
python3 check_progress.py --logs
```

The monitor uses the paired simulation's 400 completion files and 28 five-dataset blocks per replicate, counting each block once. The 64 enrichment array tasks produce 298 chunks. The follow-up has 32 colocalization batches and separate CS and recurrence jobs. Its job IDs come from the last entry for each stage in the latest run's `jobs.tsv`. Pass `--run RUN_ID` for an earlier follow-up. The four main job IDs are specific to the December 22 submission. A resubmission can reuse its checkpoints under different Slurm IDs.

Check the report and pack jobs for COMPLETED and inspect the indicated output paths. An empty queue, a pilot audit file or a completed worker array alone cannot establish report success. ZIP checks read the central directory and expected table sizes only. The [follow-up guide](../script/enrichment/stratified/README.md) gives the separate launch command and transfer instructions. Keep the full MIX `tables/` folder for detailed overlaps alongside both review ZIPs.

```bash
cd /project2/mstephens/wdenault/susie_mix
sim=output/slider_small_delta/paired_snp_full
key=775a3f3063e2bd32a134ce74390bf8ff
mix=summary/susie_mix/iteration_018_snp/$key
enr=enrichment/comparison/mix18_segdup
squeue -u "$USER"
find "$sim" -name complete.rds | wc -l
find "$mix/chunks" -name 'chunk_*.rds' | wc -l
# Once the dependent reports have started
tail -n 20 "$sim"/report_*.log
tail -n 20 "$enr"/logs/mx18report_*.log
ls -lh "$sim/summary/mix_purity_contrasts.csv" "$enr/$key/review.zip"
```

The expected final counts are 400 replicates and 298 chunks. The key above is from the successful post-cleanup preflight. Use the printed key if inputs have since changed. A successful enrichment report prints `Transfer`. Bring back the simulation `summary/` directory and the enrichment `review.zip`. Preserve worker chunks on RCC. The ZIP includes `cs_counts.csv`, `all/` and `no_segdup/`. Compare `original` with `any_member` at cutoff 0.50. Read `gain_pct` for the relative increase and `pct_net_retained` for how much of the original net difference remains.

If one submission fails, check the queue before retrying. Once the affected jobs have stopped and any errors are fixed, resume only the affected study. The following independent commands apply after successful pilots.

**Simulation only**

```bash
cd /project2/mstephens/wdenault/susie_mix
(
  set -e
  module load R/4.2.0
  module load gsl
  unset R_LIBS
  export R_LIBS_USER="$HOME/R/frozen_slider_001_R42"
  Rscript --vanilla delta_mix_snp/run.R full
)
```

**Enrichment only**

```bash
cd /project2/mstephens/wdenault/susie_mix
bash enrich_segdup/run.sh full
```

## Optional local reproduction of the earlier follow-ups

These reports already exist on the laptop. They use the verified additive and two Slider comparisons. They do not add MIX to colocalization. The signed analysis covers positive and negative delta at lfsr below 0.05, low-purity additive overlaps and recurring gene–SNP pairs across tissues. Its duplication sensitivity removes affected credible sets while retaining the original background. The four-method RCC analysis separately recomputes masked backgrounds.

For fresh copies, use the local R console. Keep the original reports. Each invocation below writes to a fresh directory.

```r
setwd("C:/Document/Serieux/Travail/Data_analysis_and_papers/susie_mix")
id <- format(Sys.time(), "%Y%m%d_%H%M%S")
follow <- "slider_fit_npmle_unimod/summaries/followup"
enrich <- file.path(follow, "enrichment", "8f79c76c10da0bff72ac3bb867abdb24")
both <- file.path(follow, "both", "94cfcce881b98d68571164dbf11a29c1")
out <- paste0("plot/enrichment/slider_8f79c76c_", id)
run_report <- function(script, ...) {
  exe <- file.path(R.home("bin"), if (.Platform$OS.type == "windows") "Rscript.exe" else "Rscript")
  status <- system2(exe, c("--vanilla", shQuote(c(script, ...))))
  if (status != 0L) stop("Failed to render ", script)
}
run_report("script/analysis/slider/delta_enrichment.R",
           paste0("enrichment/comparison/delta_8f79c76c_", id))
run_report("script/analysis_slider_npmle_unimod/enrichment_report/report.R", enrich, out)
run_report("script/plot/enrichment/slider_dnase.R", out, file.path(out, "dnase"))
run_report("script/plot/coloc/report.R", both, paste0("plot/coloc/slider_94cfcce8_", id))
```

The last command uses existing colocalization results to report H4 support and changes in the top shared SNP at a fixed GWAS component. No new GWAS download or analysis job is involved.
