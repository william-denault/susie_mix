# Lead SNP frequency and the slider

Run the scripts from the susie_mix root. The empirical summaries use one lead
per reported credible set. SNPs can recur across genes and tissues.

```r
source("script/analysis/slider_lead_maf.R")
a <- slider_lead_maf()
a$overall
a$bins
# RCC, one frequency per SNP across all 866 genotyped donors
b <- slider_lead_maf(source = "full", maf_basis = "cohort")
b$bins
```

- The fitted-donor SNP MAF is the smaller allele count divided by twice
  the number of donors in the fit. The cohort option reads the union of
  the two priors' lead SNPs with PLINK once and uses the same MAF for a
  given SNP across all genes and tissues. Both preserve the effect allele
  used by the workhorse. The allele counted in a fit was oriented to the
  minor allele in the original 866 donors, prior to matching tissue donors.
- The local 0.05 exports contain all leads called at that threshold.
  They support sign and magnitude summaries conditional on selection.
  Eligible counts and detection rates are NA for these exports. On RCC,
  full delta_summary.rds files enable the 0.10 threshold too, as well as
  fractions estimable and detected. The denominator of the latter is
  reported CS leads with a free slider. No refits are needed. Existing
  slider_lead_effects_{prior}.rds home caches enable beta versus delta
  scatterplots in MAF bins after matching. Without a cache beta is NA.
- Output goes to output/slider_lead_maf, with a separate cohort subfolder
  for the 866-donor analysis. Bins include the upper endpoint. Sex5 comprises
  ovary, prostate, testis, uterus and vagina. Four omits testis. Other22
  excludes Sex5. rho_delta and rho_abs_delta are Spearman correlations
  among calls. In slopes.csv, the MAF coefficient is per 0.10 increase
  with tissue fixed effects. The negative_delta_pp outcome is the percentage
  with a negative estimate. Approximate 95% intervals use a sandwich variance
  clustering the same genomic 1 Mb block across genes and tissues. Shared
  donors and LD across block boundaries can still induce dependence. The
  min10 analysis requires at least ten donors per genotype class. Treat
  slopes as descriptive, especially when expression, tissue and sample
  size covary.

## Paired single-SNP simulations

Run from the `susie_mix` root with `susieRSlidePrior` 0.3.0 installed.
If needed, set `SLIDER_R_LIBRARY` to the library containing the package.
The data are simulated using the priors and fit helpers in the repository.
The simulation needs neither GTEx donor data nor PLINK.

```sh
Rscript --vanilla script/sim/run_slider_maf.R 4
```

The optional arguments are workers (default 1), replicates per MAF (100)
and output directory, in that order. For a quick installation check,
`Rscript --vanilla script/sim/run_slider_maf.R 2 1` writes a one-replicate
run to `output/slider_maf_reps_1`. The standard run uses `output/slider_maf`.
Repeat the same command to reuse completed MAF checkpoints.

Alternatively, run in R.

```r
source("script/sim/run_slider_maf.R")
tab <- run_slider_maf(workers = 4)
tab$pooled
subset(tab$rates, truth_group == "nonadditive" & cutoff == .05)
```

`pooled.csv` sums counts over frequencies separately at slider lfsr < 0.05
and < 0.10, for each prior and for both unranked (`raw`) and rank-normalized
(`gtex`) data. Each analysis selects calls independently on the same counts.
`same_sign` counts calls where estimated beta and delta agree in sign.
`both_correct` counts calls where each sign matches its own truth. It is
undefined for additive controls because their true delta is zero.
Both percentages use the number of calls as denominator. The pooled
results reflect how many calls each frequency contributed. Use `rates.csv`
for individual frequencies. Add `plots = TRUE` in R for optional figures.

The same 100 replicate seeds are used at each of nine target frequencies.
Each draw starts with 866 genotypes. We orient and filter in this sample,
retain the first 450 donors, then check genotype counts without redrawing.
Zero eligible draws yield an undefined conditional rate and a zero overall
rate. The five-donor rule and strict cohort MAF above 5% both matter.
The input frequency is the generating parameter. The realized frequency
can differ. True signs are assigned after orientation.

The [original count model](../sim/README_single_snp_direction.md) uses both
blood vessel priors, dispersion 0.15 and midpoint 10. Each eligible draw
has 60 non-additive cases (10 signed beta values by six nonzero signed delta
values) and 10 additive controls. Counts are shared between the unranked
and GTEx-normalized analyses. The simulation represents a balanced effect
grid at a single SNP and has no competition among linked variants.

In output/slider_maf/rates.csv, pct_all includes ineligible draws in the
denominator. pct_eligible restricts to eligible draws. pct_negative and
pct_same refer to the signs of the estimated parameters among calls.
pct_both_correct compares each estimate to its own true sign, excluding
additive controls. Monte Carlo standard errors use independent replicate
blocks within each target frequency. Compare mean_abs_true_beta_all with
mean_abs_true_beta_called to see how selection changes the mean absolute
simulated effect in count units. by_effect.csv stratifies eligible trials
by true beta and delta. Test with
`Rscript --vanilla script/sim/tests/test_slider_maf.R`.
