# Why the historical power gain and the GTEx count gain differ

The [R analysis](purity_attribution.R) reads the archived uniform experiment, matched report 65717571 and the 398,256 paired GTEx gene–tissue summaries. All results below require minimum absolute correlation above 0.50 unless indicated. Each method uses its historical predictor coding. The CS level is 95%. The GTEx comparison includes segmental duplications.

## Which phenotypes contributed to the old plot?

The [historical pool](../../../summary/simulation/purity_attribution_65717571_v1/historical_pool.csv) used a uniform Slider prior, 500 donors per locus, one to four causal SNPs and total PVE of 10–40%. Every causal SNP had nonzero δ. The archived baseline and uniform Slider results agree with the rerun on the 49,600 shared phenotypes. Slider gained 6,251 net recoveries out of 126,400 causal SNP occurrences. Fixed magnitudes 0.75 and 1 contributed 5,505 of those gains. Removing these two scenarios reduces the advantage from 4.95 to 0.79 percentage points. The remaining pool includes magnitudes 0.35 and 0.50 and mixed effects. Restricting to fixed magnitudes 0.05, 0.10 and 0.20 gives −0.79 points. The additive controls were added later.

## Where do the extra GTEx sets come from?

The [counts](../../../summary/simulation/purity_attribution_65717571_v1/cs_counts.csv) classify each pair by its SuSiE 1.0 result before counting high-purity NPMLE Slider sets. Each pair appears once.

| Baseline status | GTEx pairs | GTEx net CSs | Additive simulation phenotypes | Simulation net CSs | Simulation net causal SNPs recovered |
|---|---:|---:|---:|---:|---:|
| Only low-purity CSs | 27,851 | +1,682 | 338 | +15 | +11 |
| No reported CS | 348,279 | +274 | 4 | 0 | 0 |
| At least one high-purity CS | 22,126 | +24 | 6,058 | −9 | −47 |
| Total | 398,256 | +1,980 | 6,400 | +6 | −36 |

In the first GTEx row, 1,631 Slider sets overlap a low-purity baseline set. Of those, 1,601 occur in fits without a retained Slider CS with δ lfsr below 0.05. Counting only the first two rows allows gains by construction. The last row before the total includes losses. In GTEx, there were 116.6 low-purity-only pairs per 100 retained SuSiE sets, compared with 2.8 in the strictly additive simulations. The corresponding yields of overlapping Slider sets in fits without a call were 5.75 and 4.14 per 100 low-purity-only pairs. The latter is based on only 14 sets. These rates describe selected groups. They cannot establish which GTEx sets contain a causal SNP.

## Does Slider preserve power when δ is hard to detect?

[Paired estimates](../../../summary/simulation/purity_attribution_65717571_v1/paired_delta.csv) use the same locus, causal SNPs, effect signs, noise, K and PVE for each nonzero scenario and its strictly additive control. The simulation rescales the signal to preserve PVE. Each causal SNP counts once per phenotype. A call requires at least one retained Slider CS with δ lfsr below 0.05. The exploratory subset `neither_called` requires no such call in either Slider fit, including fits with zero retained sets. This selection uses the fitted results and changes across rows. It does not estimate a causal effect of making a call.

| True absolute δ | Causal SNP occurrences in selected pairs | NPMLE power difference vs SuSiE, percentage points (95% Monte Carlo interval) | Difference on the same draws at δ = 0 |
|---|---:|---:|---:|
| 0.10 | 15,268 | −0.09 (−0.32 to 0.15) | −0.22 |
| 0.20 | 13,982 | +0.17 (−0.08 to 0.42) | −0.27 |
| 0.35 | 10,855 | +1.08 (0.72 to 1.43) | −0.26 |
| 0.50 | 8,194 | +1.76 (1.30 to 2.21) | −0.26 |

At 0.35 the selected pairs show 221 fewer recoveries for SuSiE and 76 fewer for Slider relative to their own matched additive controls. Slider therefore loses less power. The gain over SuSiE is concentrated in multiple-causal phenotypes (+118 recoveries with two to four causal SNPs, −1 with a single causal SNP). Under common dosage LD the pooled contrast is +1.11 points. Without any purity filter it is +0.51 points.

In the CSV, `native` denotes historical purity, `raw` denotes common dosage LD and `all` denotes no purity screen. Each `_vs_zero` contrast subtracts the method difference on the same draws under additivity. All intervals are pointwise paired normal approximations using 200 sign-balanced blocks. The `all` scope includes every draw and should be used for unconditional performance. The [input manifest](../../../summary/simulation/purity_attribution_65717571_v1/inputs.csv) records checksums. From the project root, run `Rscript --vanilla script/analysis/credible_sets/purity_attribution.R purity_attribution_65717571_v2` with a fresh ID.

## What remains unresolved

Only filtered Slider sets are available in the GTEx exports. To isolate the source of the change, reconstruct unfiltered sets from the original fits and evaluate all methods using the same dosage LD. Compare SuSiE 1.0, Slider with a point mass at δ = 0 and Slider NPMLE under identical settings. Include realistic donor counts, null loci and weak signals below 10% PVE, and match the GTEx preprocessing and fitting procedure. Report both directions of threshold crossing, coverage, unique causal recoveries and spurious sets in null loci.
