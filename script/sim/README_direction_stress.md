# Can phenotype processing produce directional non-additivity?

The injected SNP has a strictly additive conditional mean on the original
depth-adjusted count scale. The experiment asks how often SuSiE-slider
reports a nonzero slider on each analysis scale, and how often the estimated
heterozygote mean lies above the midpoint among those calls.

## Run

Use R from the root of the `susie_mix` repository. The four scan helpers
in `slider_fit_npmle_unimod/runtime` and `script/sim/data/direction_priors.csv`
are versioned inputs. The latter is a copy of the 54 tissue-by-prior rows
produced by `script/figure_manuscript/01_priors.R` from the archived scan.
No pre-existing outputs, donor genotypes, expression matrices or PLINK are needed.
Use the installed susieRSlidePrior 0.3.0 package. If needed set
`SLIDER_R_LIBRARY` to the R library containing the package before launching
R. The project tree also supports its existing `environment/library.path`.

```r
source("script/sim/slider_direction_stress.R")
s <- slider_direction_stress("pilot")
s$pooled
s$paired
r <- slider_direction_stress("regional")
```

The pilot uses one fitted component and 24 candidate variants before QC, with
one causal SNP. There are 48 simulated regions per block. Use `blocks=1L`
for a quick check. The default 25-block analysis uses 1,200 simulated regions,
each evaluated in five arms under two priors, giving 12,000 fit attempts.
The regional check uses the first block and the GTEx setting of ten fitted
components. It reuses the same draws as block 1. Neither check represents the
natural frequency of these scenarios in GTEx.

To regenerate Supplementary Figure S41 after the default pilot, run the
following code. The bundled tables allow redrawing without any refitting.

```r
source("script/figure_manuscript/09_direction_stress.R")
save_stress_inputs()
build_stress_pilot()
```

For a larger run on RCC, run the commands below from the repository root.
The wrapper loads `R/4.2.0` and `gsl`, checks the Slider package
version and limits library thread counts. The array uses 50 independent blocks
and up to eight concurrent CPU cores. Wait for all tasks before collecting.
The account and partition are at the top of the batch script.

```sh
bash script/sim/run_direction_stress.sbatch test
sbatch script/sim/run_direction_stress.sbatch
# Once all array tasks have finished
bash script/sim/run_direction_stress.sbatch collect
```

The full design evaluates 27 tissues, 3 count levels, 2 effect sizes, 2 signs
and 50 blocks, or 16,200 regions and up to 162,000 fit attempts at L=10.
The single-process command `slider_direction_stress("full")` runs the same
design sequentially. Each block is saved separately. Rerunning resumes from
completed blocks. Collect with the same software, code, settings and block
count. Use a different `out` directory for changed settings. Output defaults
to `output/slider_direction_stress/<mode>`. A smaller custom example follows.

```r
d <- direction_design(tissues=c("Brain","Blood Vessel"), reads=c(2,40),
                      effects=c(.25,.5), phi=c(0,.15), maf=.35)
s2 <- slider_direction_stress("regional", design=d, blocks=3L,
                              out="output/slider_direction_stress/brain_vessel")
```

## What is paired

- For each tissue and scenario the script generates genotypes in 866
  synthetic donors. The causal SNP has allele frequency 0.32 before sampling.
  Roughly half the markers copy the causal haplotypes with probabilities
  from 0.95 down to 0.4. Other markers are independent. The scan performs
  global allele orientation and QC, followed by tissue-specific QC.
  The causal variant must have at least five donors per genotype class.
- Tissue sample sizes and both fixed 17-point priors are taken from the
  original prior table. The pilot includes uterus, testis, brain and blood
  vessel. Sex is constant in the five sex-specific tissues. Other tissues
  use independent Bernoulli(0.5) draws. Library sizes are log-normal with
  median 30 million and log SD 0.35. Donor and variant data are synthetic.
- At genotype g, the expected count in donor i is
  `(library_i / mean_library) * q * (1 + sign * a * (g-1))`.
  The heterozygote value is exactly the mean of the homozygote values for
  either sign. The code checks this before sampling. Values of q are 0.05,
  2 and 40. Values of a are 0.4 and 0.8. These include deliberately strong
  allelic effects. Negative-binomial variance is `mu + phi * mu^2` with
  phi = 0.15 by default. Setting phi to 0 gives Poisson counts. The two
  slopes use the same random quantiles, genotype matrix, depths and sex.
- Both priors and all count transformations use the same realized counts
  within each direction. The fitted priors are held fixed and never learned
  from the simulations. The analysis retains all reported credible sets
  and omits leads whose slider is fixed at zero. No PIP cutoff is imposed.

## Phenotypes

| Arm | Construction |
| --- | --- |
| raw | Divide by relative library size, regress on sex and rescale residuals to unit SD. |
| rank1 | Apply log1p to depth-adjusted counts, transform average ranks to normal scores and regress on sex. |
| gtex | Use the scan function ia_pheno, including a second normal-score transform of the regression residuals. |
| tie_safe | Replace the sex regression residuals with direct within-sex centering before the second transform to preserve exact ties. |
| gaussian | Use an additive, constant-variance Gaussian phenotype matched to the mean-specific variance at q, adjust for sex and rescale. |

For equal integer counts, division by library size can separate positive
values. For zeros there is an exact tie before sex adjustment. The
`split_zero` diagnostic checks for any within-sex difference in residuals
for zero-count donors before the second transform, including machine-level
roundoff. The logarithm is monotone and by itself does not change ranks.
Gaussian rows carry the matched count simulation's zero fraction and
tie diagnostic only as pairing labels.

## Read the outputs

- `fits.csv` includes all attempts, including zero-variance phenotypes and
  regions with no CS. `D` is the heterozygote sample mean minus the average
  of the homozygote sample means at the true SNP in phenotype SDs, before
  selection. `leads.csv` gives one row per estimable lead, including its
  identity relative to the injected SNP and the conditional joint posterior
  mean of beta times delta.
- `pooled.csv`, `by_scenario.csv`, `by_sign.csv`, `by_zero.csv` and
  `status.csv` report counts and percentages. The zero limits are cumulative.
  `call_fit_pct` is the fraction of usable fits with a call. `call_pct` is
  the fraction of estimable CS leads with SNP-level delta lfsr below 0.05.
  `called_same_pct` uses the signs of the two posterior means, as in GTEx.
  `called_joint_positive_pct` instead examines the sign of the posterior
  mean of the product. Neither statistic is a posterior probability.
- `paired.csv` compares the same usable regions in two arms. Each arm
  selects its own leads. Monte Carlo standard errors use independent blocks
  of the whole design, retaining dependence across signs and arms. Missing
  values indicate an unavailable denominator or inadequate replication.
  The summary PNG shows call yield alongside agreement among calls.
- A sign-reversal control fits y and -y at an injected non-additive locus.
  It checks that the effect and joint deviation reverse sign while the
  slider, lfsr and PIPs remain the same. It is excluded from all rates.

The experiment tests whether the observed pattern is possible under raw-scale
additivity. It does not estimate how many GTEx loci are affected. The count
mean and variance, genotype frequencies, local LD and effect distribution
are specified by design. Empirical tissue priors are reused. A departure
on the transformed scale can be real on that scale even under a strictly
additive original mean.
