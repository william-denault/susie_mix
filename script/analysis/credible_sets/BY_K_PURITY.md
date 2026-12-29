# Fine-mapping by causal count and purity

The [interactive explorer](../../../plot/simulation/small_delta/by_k_purity_65717571_v1/by_k_purity.html) combines the archived simulations and paired run 65717571. Click a count to switch both panels. Click a curve to change the purity cutoff. The [PDF](../../../plot/simulation/small_delta/by_k_purity_65717571_v1/by_k_purity.pdf) uses a common scale across K for each outcome on each page. K means the true number of causal SNPs per phenotype. Each study used 500 donors and allowed up to ten fitted components.

| Pages | Comparison |
|---|---|
| 1–6 | Absolute δ of 0.50, 0 and 1 in turn, with the original and paired studies side by side on consecutive pages |
| 7–8 | All simulated effects in each study, including additive and mixed scenarios |
| 9–13 | Absolute δ of 0.05, 0.10, 0.20, 0.35 and 0.75 in the paired study |
| 14–15 | Mixed magnitudes, K = 2–4 |
| 16 | Fitted Slider coding in the paired study at absolute δ of 0.50 |
| 17–24 | Absolute δ of 0.50 at each of the four main PVE levels |
| 25–32 | A single signed δ shared by every causal SNP in the phenotype |
| 33 | Original 5% PVE sensitivity at absolute δ of 0.50 |

## How to interpret the numbers

The [complete estimates](../../../summary/simulation/by_k_purity_65717571_v1/estimates.csv), [pooled results](../../../summary/simulation/by_k_purity_65717571_v1/pooled.csv) and [absolute δ of 0.50](../../../summary/simulation/by_k_purity_65717571_v1/half_delta.csv) give counts at strict minimum absolute correlation thresholds from 0.50 to 0.99. The pooled PVE rows combine 10%, 20%, 30% and 40%. PVE is the total across causal SNPs. At fixed PVE, increasing K spreads the signal across more variants.

- Power equals the total distinct causal SNPs recovered in the union of retained 95% sets, divided by the total number of causal SNPs, counting occurrences separately across phenotypes. A phenotype with zero retained sets contributes K to the denominator.
- Coverage equals the number of retained sets containing at least one causal SNP divided by all retained sets. A SNP can cover several sets and a set can recover several SNPs. Missing coverage indicates no retained sets. Rings indicate fewer than 30 retained sets.
- Pooling sums counts before division. At a fixed magnitude, the paired study contributes 1,600, 3,200, 4,800 and 6,400 causal SNP occurrences at K from 1 to 4. The original study includes every allocation of signs at a fixed magnitude, so larger K has additional weight. Compare methods within study. The experiments differ in causal eligibility, allocation weights and effect grids.
- The default includes all sign allocations at the specified magnitude. The signed view requires every causal SNP to have the same signed δ. Selecting both signs requires at least one of each. Mixed magnitudes in the original study can include additive effects. The paired mixed scenarios use distinct magnitudes from 0.05 through 0.50. The full-design aggregate weights each simulated observation equally within its denominator.
- Original purity uses each model's predictors and the saved 100-column sample for large SuSiE and MIX sets. The original analysis retained sets at or above 0.50. No archived retained set tied at 0.50. The paired study defaults to common dosage LD and also offers the fitted Slider coding. Original MIX formed sets on coding columns. New SNP-first MIX sums coding probabilities within each component before constructing sets. Coding-first sensitivity estimates remain in the CSV.
- Differences are in percentage points against SuSiE 1.0. The paired normal intervals use seed clusters in the original and sign-balanced replicate blocks in the new experiment. The CSV keeps untruncated pointwise limits. The change in gain subtracts the power contrast at 0.50 from the contrast at the selected cutoff and accounts for pairing across cutoffs.
- Retention divides each method's causal recoveries at the selected threshold by its own recoveries at 0.50. Sets are nested as the filter tightens. The new higher-threshold summaries store counts per phenotype. For K above one, these counts cannot identify which causal SNPs are shared across methods.

## Inputs and checks

The [archived extraction](by_k_archive.R) reads 600 checkpoints from `simulation_results`, projects MIX onto SNP identities and evaluates the union of covered SNPs at every threshold. It retains 239,440 phenotypes across five PVE levels. The [17 incomplete cells](../../../summary/simulation/by_k_purity_65717571_v1/incomplete_cells.csv) comprise 45 zero-variance errors at K = 2 and 515 unsaved draws across two K = 4 mixed configurations. Their available paired observations remain included. The paired report includes 56,000 phenotypes, with the same draws across methods.

The [analysis](by_k_purity.R) verifies 1,050 original method and scenario summaries against the publication cache. The [checks](by_k_checks.R) verify K = 1 against all 9,058 previous estimates, pooled counts against each partition, and common-LD and native summaries against RCC tables. Input and output hashes, the page index, session information and per-checkpoint caches are in the [run folder](../../../summary/simulation/by_k_purity_65717571_v1). Keep the cache and manifests local.

## Reproduce

Run from the project root in R 4.2 or later with Cairo. Choose a fresh ID and a worker count suitable for the machine. The second argument defaults to one. The script reads about 34 GB of archived inputs without refitting. An interrupted archive extraction resumes from verified cells under the same ID. The optional verification command rechecks all file hashes.

```bash
Rscript --vanilla script/plot/simulation/by_k_purity.R by_k_purity_65717571_v2 6
Rscript --vanilla script/analysis/credible_sets/by_k_checks.R by_k_purity_65717571_v2
```

The [driver](../../plot/simulation/by_k_purity.R) uses the [R drawing functions](../../plot/functions/by_k_purity.R) and [HTML template](../../plot/functions/by_k_purity.html). The self-contained HTML embeds only aggregate estimates.
