# One causal SNP across credible-set purity cutoffs

The [explorer](../../../plot/simulation/small_delta/k1_purity_65717571_v1/k1_purity.html) opens at |δ| = 0.50 and purity above 0.95. Click a chart to change the cutoff. The [PDF](../../../plot/simulation/small_delta/k1_purity_65717571_v1/k1_purity.pdf) separates the signs. Pages 1–2 show the five common effects, pages 3–5 show additional magnitudes and page 6 changes the purity definition for the new simulation. Pages 7–26 repeat the first five pages at 10%, 20%, 30% and 40% PVE in turn. Page 27 shows the original 5% PVE results separately.

## Rebuild from saved simulations

Run with R 4.2 or later and Cairo graphics at the project root. Use a fresh identifier. No refits or Slurm submissions are needed.

```bash
Rscript --vanilla script/plot/simulation/k1_purity.R k1_purity_65717571_v2
Rscript --vanilla script/analysis/credible_sets/test_k1_purity.R k1_purity_65717571_v2
```

The [driver](../../plot/simulation/k1_purity.R) reads the [original checkpoints](k1_purity_archive.R), [aggregates paired draws](k1_purity.R) and builds the [PDF](../../plot/functions/k1_purity.R) and [HTML](../../plot/functions/k1_purity.html). Local input paths and hashes appear in [inputs.csv](../../../summary/simulation/k1_purity_65717571_v1/inputs.csv). Only aggregate results are embedded in the HTML. The analysis verifies all 75 original single-causal-SNP cells at the publication threshold, then checks the new results against the dosage and model-specific summaries.

## Denominators and pairing

Both experiments simulated 500 donors and fitted up to ten components. K = 1 refers to a single true causal SNP. The original archive has 400 replicates per signed effect and PVE, including 5%. The paired experiment has 400 per magnitude and PVE, divided evenly between signs for nonzero effects. Pooled rows use 10%, 20%, 30% and 40% PVE. Pair methods within an experiment. The original causal eligibility rules depended on coding and the two experiments have different draws.

- The [original CS metric](../../simulatio_script_plot/simulation_metric_helpers.R) counts a causal SNP once when it belongs to one or more retained 95% credible sets. Power divides by all simulated causal SNPs, including those in fits without a retained set. For K = 1 each phenotype contributes one trial. Coverage divides retained sets containing a causal SNP by all retained sets. Two distinct sets containing the same SNP both contribute to coverage.
- The original fits used a minimum absolute predictor correlation of at least 0.50. No retained single-causal-SNP set tied at 0.50. All new curves apply a strict greater-than rule. The archive preserves model-specific purity, including the 100-column sample used in large SuSiE and MIX sets. Slider used a uniform prior over 17 grid points. MIX selected coding columns before mapping to SNPs.
- The main new curves apply the same SNP dosage correlations to all methods. The alternative uses the fitted Slider coding for Slider. New MIX plots combine coding probabilities by SNP within each component before forming sets. The [estimates](../../../summary/simulation/k1_purity_65717571_v1/estimates.csv) also retain coding-first MIX under native coding LD (`mix_old`) and under dosage LD (`mix_coding_first_dosage`).
- Power and coverage are percentages. Differences from SuSiE 1.0 are percentage points. Intervals use a pointwise normal approximation with paired influences clustered over 400 seeds or 200 sign-balanced blocks. The CSV gives untruncated bounds. Interpret coverage cautiously for small denominators.

## Distinguishing retention from discovery

`gained` and `lost` count discordant recoveries at the chosen cutoff. `gained_already_additive_at_50` counts gains where SuSiE recovered the same causal SNP at 0.50. `gain_change` is the paired difference in power gains between the chosen cutoff and 0.50. Its interval incorporates reuse of the same phenotypes at both thresholds.

At |δ| = 0.50 and purity above 0.95, the paired NPMLE analysis under common dosage LD recovered 76 causal occurrences missed by additive SuSiE and lost 22, a net 54 of 1,600. Of those 76, additive SuSiE had recovered 66 at 0.50. In the original study the corresponding counts were 205 gained, 84 lost and 173 already recovered at 0.50. This identifies a mechanism by which a stricter purity cutoff can increase the difference in power. The simulations alone cannot assign a true-positive rate to additional GTEx sets.
