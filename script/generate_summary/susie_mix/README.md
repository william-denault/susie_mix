# SuSiE-MIX at the SNP level

Use this analysis to ask how many signals survive a common dosage LD filter. A change in credible set (CS) counts can reflect differences in resolution or purity. Power and coverage require simulated truth.

## Calculation

For each active component (`V > 1e-9`), sum the additive, recessive and dominant alpha values for the same SNP. Order those sums and take the shortest prefix reaching 95% mass. Resolve ties by dosage column order. Count identical sets once, keeping the first active component. A SNP can belong to overlapping sets from distinct effects.

The marginal PIP is one minus the product of the component exclusion probabilities. It includes all active components, even those without a retained CS. For both models, purity is the minimum absolute Pearson correlation over **all** SNP dosage pairs in the fitted donors. Singletons have purity one. The primary cutoff is strictly greater than 0.5. In fast mode a blank purity indicates a set already proved to fail that cutoff before finishing all LD blocks. All retained minima are exact.

The coding shares divide each coding's alpha mass by the corresponding total mass. At a CS they use the mass inside that set. At a member they use the mass at that SNP in that component. At a unique SNP they use the masses summed over active components. These last sums can exceed one. Availability of alternative codings depends on genotype counts, and the coding prior influences these shares. A large non-additive share is descriptive and has no calibrated Slider lfsr interpretation.

## Run on RCC

Upload this directory into the existing project. The driver reads the completed iteration 18 manifest, markers, priors and saved weighted fits in `results_em/iteration_018`, and the paired original fits in `results/<gene>.rds`. It reuses `script/analysis` and `script/scan_tissue_attempt` for metadata checks and GTEx v8 reconstruction. It requires data.table, matrixStats, gzip support for fread and the original GTEx inputs with PLINK 2. The default GTEx directory is `/project2/mstephens/gtex`, overridden by `GTEX_DATA_DIR`.

The driver performs no refitting. Each worker reads the expression matrix once and reconstructs genotypes only for genes with active components. PLINK uses R's temporary directory. Use a compute allocation for the pilot. It stops at the first gene with a retained MIX set among the first 20 genes.

```bash
cd /project2/mstephens/wdenault/susie_mix
module load R/4.2.0
module load gsl
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
export DRIVER=script/generate_summary/susie_mix/run_iteration18.R
export MIX_SNP_TRACK=verified_bed
srun --account=pi-dfreedman --partition=caslake --cpus-per-task=2 --mem=64G --time=01:00:00 \
  Rscript --vanilla "$DRIVER" pilot
```

After a successful pilot, run the following from the same shell. These resource requests are starting values. Each task skips completed chunks on retry, so the worker count can be adjusted between attempts. Avoid concurrent runs of the same chunks.

```bash
id=$(sbatch --parsable --account=pi-dfreedman --partition=caslake --job-name=mix18 \
  --array=1-32%8 --cpus-per-task=2 --mem=64G --time=23:00:00 \
  --wrap='Rscript --vanilla "$DRIVER" run "$SLURM_ARRAY_TASK_ID" 32') &&
sbatch --account=pi-dfreedman --partition=caslake --job-name=mix18_report \
  --dependency="afterok:$id" --mem=48G --time=02:00:00 \
  --wrap='Rscript --vanilla "$DRIVER" combine'
```

Use the same `MIX_SNP_TRACK` for pilot, workers and combine. The example uses `verified_bed`, which reads `slider_fit_npmle_unimod/summaries/followup/enrichment/latest_verified.txt`, its annotation manifest and the 66 cached GRCh38 BED files. It reports phastCons 100-way elements, pooled DNase clusters and segmental duplications separately. Every track file enters the checkpoint signature. Each worker loads chromosome intervals on demand and annotates the union of SNPs once per gene. A one-based SNP position maps to the zero-based BED position one base earlier, with the end excluded. Overlapping intervals count once. Autosomal SNPs outside all intervals score zero. Chromosomes without a cache remain unmeasured.

For one custom binary annotation, set `MIX_SNP_TRACK` to an RDS file containing a numeric or logical vector named by the exact full saved SNP IDs. A measured negative is zero. Missing keys and NA values are unmeasured. A positive-only list lacks measured controls. Leave the variable unset to run the R driver without enrichment.

## Read the results

Under `summary/susie_mix/iteration_018_snp/<run key>/`, the pilot and final tables are separate. A run key identifies the R code, manifest, priors and optional track. Checkpoints assume the input scans, data and reconstruction helpers stay unchanged. Only combine chunks from the same immutable inputs.

* `tables/totals.csv` and `purity_counts.csv` give paired totals before filtering and at progressively higher cutoffs. `n_reference` means additive SuSiE. Both models use the same SNP-level rules in this reanalysis, so totals may differ from earlier exported summaries.
* `regions.csv` includes every paired gene and tissue, including zero-CS pairs. `overlaps.csv` gives every retained intersecting pair and its Jaccard index. Distinct overlapping CS counts are in the regions table. `exclusions.csv` records failed or unpaired cases when present.
* `mix_cs.csv` and `additive_cs.csv` cover all distinct CSs. `members.csv` gives coding fractions for retained MIX members. `snps.csv` is the union of retained SNPs from either model, one row per gene, tissue and SNP.
* Optional `pip_bins.csv` counts tested, measured and annotated SNPs by track, model and gene–tissue pair. It stores occupied bins. Its background uses **all** common tested SNPs, including regions without a CS. `pip_profile.csv` reports all bins and pooled fold enrichment relative to each track's measured background. Bins include their lower endpoint. Exact PIP one has its own bin. No uncertainty intervals are inferred here.

## Reuse and test

```r
source("script/generate_summary/susie_mix/mix_snp.R")
# map[j] is the column of X for model predictor j.
# coding[j] is "additive", "recessive" or "dominant".
f <- mix_snp_fit(fit, map, coding, X, details = TRUE)
f$sets$cs
f$cs_summary
f$members
f$snps  # full tested SNP table, including SNPs outside retained sets
```

```bash
Rscript --vanilla script/generate_summary/susie_mix/tests/test_mix_snp.R
Rscript --vanilla script/generate_summary/susie_mix/tests/test_iteration18.R
# Optional when the verified enrichment cache is present
Rscript --vanilla script/generate_summary/susie_mix/tests/test_verified_bed.R
```

The first test also checks a fitted synthetic model when susieR is installed. The second exercises pilot, resume and combine on synthetic files and donor data. It substitutes in-memory genotypes for the GTEx and PLINK reads.
