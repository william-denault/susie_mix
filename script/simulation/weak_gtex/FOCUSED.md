# GTEx LD simulations at 10% and 20% PVE

Run from the existing Midway3 susie_mix project. This bundle is independent of weak_gtex.zip. Use one bundle for the chosen design. No previous simulation is required.

```bash
cd /project2/mstephens/wdenault/susie_mix
unzip -n gtex_pve.zip
bash gtex_pve/run.sh preflight && bash gtex_pve/run.sh pilot
```

After the pilot report is complete, review the time projection and launch the full array.

```bash
bash gtex_pve/run.sh status pilot
cat summary/simulation/weak_gtex_pve10_20_pilot/COMPLETE
bash gtex_pve/run.sh full
```

Check with `bash gtex_pve/run.sh status full`. Logs and resumable checkpoints are in `simulation/weak_gtex/pve10_20_full/`. After the jobs have stopped use `bash gtex_pve/run.sh resume full` to resubmit incomplete replicates. Use a different WG_ID for an independent rerun. For an optional matched rank-normalization sensitivity, use `WG_ID=pve_rank WG_SCALE=rank bash gtex_pve/run.sh full`. This adds a separate full run. Supply the same WG_ID when checking it.

## Design

Each replicate uses one real autosomal GTEx v8 gene window, 500 kb either side of the TSS. Nested donor counts are 150, 250 and 500. Within sample size, one null has no causal SNPs. The rest cross total PVE of 10% or 20%, one to three causal SNPs, and absolute delta of 0, 0.10, 0.25 or 0.50. Signs balance across replicate pairs. Per locus, the methods share genotype matrices, causal SNPs, genetic signs and noise. Different PVE values use the same underlying signal rescaled to the target. No 1%, 2% or 5% cells are included, even in the pilot.

The six-locus pilot runs 90 phenotypes and 270 fits for timing and validation. The full run comprises 400 draws with replacement, 75 phenotypes per draw, 30,000 phenotypes and 90,000 planned fits. Of these phenotypes, 1,200 are null controls. The pooled power denominator has 57,600 causal SNP occurrences before any shared omissions for exact cancellation in LD. The default is 16 single-core caslake workers with 24 GB and 12 h per attempt. WG_PARALLEL changes the concurrency limit. The pilot projects time separately by iteration policy, sample size and null status. Queue delays, the last slow workers and variation in SNP counts may be substantial.

Historical report 65717571 used 500 donors. For purely additive simulations with one to three causal SNPs, 169 of 1,200 phenotypes at 10% PVE had exclusively low-purity baseline sets, compared with 5 of 1,200 at 20%. Use 10% to investigate threshold crossings and 20% to check a stronger signal. The 5% experience in the original manuscript experiment varied strongly by causal count. These comparisons guide the design and use the earlier fitting settings.

## Methods and interpretation

The preflight reads and checks the existing fixed-prior scan manifest, gene-specific iteration settings and source helper. The launcher loads R/4.2.0 and gsl and checks the bundle's SHA256SUMS. If necessary, it installs the bundled susieR source in a private library. The Slider runs use the frozen GTEx helper and susieRSlidePrior 0.3.0. Each gene uses the recorded budget of 100 iterations with tolerance 0.0001 or 1,000 with tolerance 0.00001. Both Slider fits use the 17-point grid. One places all mass at zero and the other uses one of 21 GTEx NPMLE priors, excluding Kidney and five sex-specific tissues. The prior tissue is independent of donor sampling.

The September additive workhorse used min_abs_corr = 0, and the Slider scan used 0.50. We use a common strict threshold in comparisons. The original additive package version is unknown. The simulation uses susieR 0.14.2 from the preceding experiments with its default 100 iterations and tolerance 0.001. All methods use unstandardized genotypes, EM prior-variance estimation, L = 10 and 95% sets.

The primary Gaussian phenotype preserves additivity on the fitted scale. The rank sensitivity uses simulated positive abundance, equal library sizes and a simulated binary sex covariate with the GTEx rank transformation. Causal variants must have at least five observations per genotype class in the smallest sample. This favors common causal SNPs. Sparse predictors are retained subject to the GTEx scan QC.

## Outputs

Open `summary/simulation/weak_gtex_pve10_20_full/purity.html` after COMPLETE appears. Keep null false detections separate from power under strictly additive genetic effects. The model comparison targets a change in CS count, coverage and unique causal SNP recovery. The observed 8.29% GTEx difference is a CS count difference.

- metrics.csv contains paired pointwise 95% Monte Carlo intervals clustered by replicate pair. Native results use the historical minimum absolute correlation, with 0 indicating no purity filter. Sensitivity rows at 0.50 recompute exact fitted coding and common dosage LD. Power counts unique causal SNPs per phenotype. Coverage counts retained sets containing at least one true SNP. For null phenotypes, any_cs_pct measures false detection.
- cs_transitions.csv splits the net change across baseline pairs with only low-purity sets, no set, or at least one passing set. Include all strata and both directions of change.
- paired_no_call.csv selects matched pairs with no retained NPMLE CS with delta lfsr below 0.05 in either scenario. It is exploratory because the selection uses fitted outcomes.
- cost.csv, timing.csv, loci_qc.csv, truth.csv and replicates.rds record provenance and numerical results. Individual-level matrices remain on RCC in worker memory or temporary storage.
