# Does normalization favour some combinations of effect and slider signs?

Run from the root of `susie_mix` with susieRSlidePrior 0.3.0. The script uses
the same fitting and normalization functions as the fixed-prior scan. The
inputs are synthetic, except for the GTEx donor number and fitted prior
weights stored in `script/sim/data/direction_priors.csv`.

```r
source("script/sim/single_snp_direction.R")
x <- single_snp_direction()
x$nonadditive
x$additive
x$paired
subset(x$by_truth, prior=="unimodal" & a==.20,
       select=c(arm,truth,beta,trials,V_zero,n_cs,calls,call_pct,
                beta_positive,beta_negative,delta_correct_pct_calls))
```

The pilot has one SNP and one fitted component. Each of 100 independent
replicates draws a genotype vector at allele frequency 0.32, library depths,
sex and uniform quantiles for sampling negative binomial counts. We use the
GTEx genotype checks and require at least five observations in each genotype
class so that the slider can vary. We reuse each draw across effect sizes,
signs and modes of inheritance. The fitted priors stay fixed within tissue.
The default Blood Vessel setting has 450 simulated donors and both priors
place positive weight at both endpoints of the slider grid.

## Data-generating model

At mean library size, the means for genotypes 0, 1 and 2 are
`q - beta`, `q + beta * delta` and `q + beta`. The homozygote midpoint
q is 10. Magnitudes of beta are q times 0.025, 0.10, 0.20, 0.40 and 0.60.
For example, with absolute beta equal to 4 the design is as follows.

| True model | Sign of beta | Mean 0 | Mean 1 | Mean 2 | True beta and delta |
| --- | --- | ---: | ---: | ---: | --- |
| Recessive (delta = -1) | Positive | 6 | 6 | 14 | Opposite |
| Recessive (delta = -1) | Negative | 14 | 14 | 6 | Same |
| Dominant (delta = +1) | Positive | 6 | 14 | 14 | Same |
| Dominant (delta = +1) | Negative | 14 | 6 | 6 | Opposite |
| Additive (delta = 0) | Positive | 6 | 10 | 14 | Undefined |
| Additive (delta = 0) | Negative | 14 | 10 | 6 | Undefined |

There is one additional null per replicate with beta zero and no identifiable
delta. The full default grid has 31 cells, two arms and two priors, giving
12,400 fits. Each expected count is multiplied by the individual library size
divided by the replicate mean library size. Library sizes have log SD 0.35
and median 30 million. Counts have variance mu + 0.15 mu^2 by default.

- `raw` adjusts counts for depth, regresses on sex and divides residuals by
  their SD. These linear adjustments leave the outcome unranked.
- `gtex` calls the scan's ia_pheno on the identical counts. It divides by
  relative depth, applies log1p and inverse-normal ranks, regresses on sex
  and applies inverse-normal ranks to residuals. Log1p preserves ranks.
- Each prior uses the same 17 weights in both arms, for all true models and
  both signs. Estimated beta magnitudes are on the fitted phenotype scale.
  Compare the signs, or use `bhat/sd_y` for a standardized fitted effect.
- The default estimator for the effect prior variance V is the scan's EM
  update. A singleton CS and PIP 1 can occur even with tiny positive V. A
  zero V implies no identifiable slider. All simulated trials stay in the
  primary rate denominator, including zero-variance phenotypes and fits
  with no CS. A call requires a CS, positive V and SNP slider lfsr < 0.05.

## What to read

Results are written under `output/single_snp_direction`. Supply a new
`out` directory to retain results from different settings.

- `by_truth.csv` gives the detection percentage per simulated trial and
  per reported CS. It includes the number of zero V fits and no-CS fits.
  The beta-positive, beta-negative and beta-zero counts are among calls.
  The direction of beta is evaluated separately from the direction of
  delta. The lfsr threshold is for the sign of delta alone.
- `nonadditive.csv` pools only the four balanced endpoint cells. Exactly
  50% of simulated cases have matching true signs. A change in this
  percentage among detected cases measures preferential selection.
  Comparing this with the estimated agreement among those same cases
  distinguishes selection from errors in sign estimation.
- `additive.csv` reports calls, sign agreement and the contribution of the
  strongest effects among simulations with strictly additive count means.
  A true slider of zero has no sign. Agreement here compares estimated signs.
- `paired.csv` compares the detection rate for dominant positive and
  recessive negative effects with the rate for dominant negative and
  recessive positive effects. `change_pp` is the GTEx gap minus the
  unranked gap, in percentage points. A positive value means increased
  preferential detection of matching signs. Monte Carlo SEs use the
  independent replicates, preserving all within-replicate pairing.
  A missing a denotes the average over the five effect sizes.
- `switches.csv` counts matched trials called in one or both arms.
  `trials.csv` contains every attempt. D is the observed heterozygote
  deviation from the homozygote midpoint in phenotype SDs before fitting.
  `priors.csv` and `run.txt` record weights and software settings.
- The PNG plots are generated with
  `script/figure_manuscript/10_single_snp_direction.R`. The plots show
  the endpoint and additive models, leaving the beta-zero control in the
  tables. They can be redrawn without refitting.

## Partial dominance and agreement by effect size

Run the complete balanced comparison at delta = 0, ±0.25, ±0.5 and ±1.
The same 100 draws per combination, five effect magnitudes and two
priors give 28,400 fits, including the beta-zero control. If the original
pilot data exist, the script reuses those controls and refits one check
cell in both arms under both priors per replicate. Otherwise it generates
the complete design. Use `reuse=FALSE` for a full fresh run.

```r
source("script/sim/run_single_snp_partial.R")
ans <- run_single_snp_partial()
ans$by_beta
ans$paired

# Redraw without fitting.
out <- "output/single_snp_partial"
ans <- render_single_snp_partial(read.csv(file.path(out,"trials.csv")),out)
```

The concordance PNGs show matching signs of the estimated beta and
delta at each absolute true beta in count units. A second view groups by
absolute fitted beta in phenotype SDs. The bins include the lower endpoint.
These bins can contain different trials before and after ranking. Use the
true beta for paired comparisons. The denominator is either
all signed CSs or all signed calls at slider lfsr below 0.05. No calls give
an undefined percentage. The six detection plots use absolute beta divided
by the midpoint q on the horizontal axis. Each shows both beta signs and
repeats the same additive control. With `base64enc` installed, the script
also produces a standalone HTML report containing all ten plots.

The `concordance/sign_*.csv` files report results by absolute delta and
beta and pooled over beta. Each analysis selects calls separately.
`pct_true_same_calls` measures whether cases with matching simulated signs
were preferentially selected. Compare with `pct_same_calls` for concordance
of the two estimates. The paired change is normalized minus unranked in
percentage points. Monte Carlo SEs linearize the two proportions within
each independent replicate. They are left undefined at 0% or 100%,
with no calls, or with fewer than two contributing replicates in either
arm. Counts of shared and arm-specific calls separate changes in selection
from reversals within the same calls. The earlier `nonadditive.csv` and
`paired.csv` still cover only the four endpoint cells with absolute delta 1.

## How often are the two signs recovered?

Run this from the project root for a direct comparison with the simulated
signs. It reuses the paired trials above and generates them if missing.

```r
source("script/sim/slider_sign_recovery.R")
r <- slider_sign_recovery()
r$overall
r$by_sign
subset(r$by_delta, abs_delta == .25 & cutoff == .05)
```

For each prior and phenotype, the analysis selects SNPs by delta lfsr
below 0.05 or 0.10. It scores the two posterior means against their own
true signs, including pairs with opposite signs. The beta and delta
signs must both be correct for a joint success. Zero or additive truths
have no defined sign pair and are excluded. Each percentage of correct
signs uses the number called in that row. The detection percentage uses
all simulated effects in the row. The three tables are saved as
`sign_recovery_*.csv` in `output/single_snp_partial`.

## Additional checks

```r
# Same random draws as the first 50 default replicates. Only weak effects.
opt <- single_snp_direction(effects=.025, reps=50L, priors="unimodal",
    variance_method="optim", plot=FALSE, out="output/single_snp_weak_optim")

# Redraw the default plots from saved trials.
source("script/figure_manuscript/10_single_snp_direction.R")
out <- "output/single_snp_direction"
plot_single_snp(read.csv(file.path(out,"trials.csv")),out)
```

Use `Rscript --vanilla script/sim/tests/test_single_snp_direction.R` to check
the six means, pairing, production phenotype, sign reversal, zero variance
and the selection contrast.
Use `Rscript --vanilla script/sim/tests/test_partial_sign_summary.R` to
check the paired changes and uncertainty estimates against known values.

In the pure dominant and recessive models two genotype classes have the
same conditional distribution at fixed depth. A common transformation
preserves that equality in the population. Differences in detection can
still arise through the relative signal and noise, group sizes, prior and
selection threshold. In the additive control all three means differ and
normalizing can itself move the heterozygote away from the midpoint.
The [earlier simulation](README_direction_stress.md) examines that mechanism
with competing regional variants. This one-tissue pilot cannot determine
the fraction of the empirical GTEx pattern attributable to either mechanism.
