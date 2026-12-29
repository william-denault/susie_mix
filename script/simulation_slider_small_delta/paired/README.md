# Matched GTEx LD simulations with uniform and NPMLE priors

Run in the original RCC susie_mix project.

```bash
cd /project2/mstephens/wdenault/susie_mix
unzip delta_paired.zip
module load R/4.2.0
module load gsl
unset R_LIBS
export R_LIBS_USER="$HOME/R/frozen_slider_001_R42"
Rscript --vanilla delta_paired/run.R preflight &&
Rscript --vanilla delta_paired/run.R full
```

This is a complete rerun. It supersedes the separate zero-only job for
this design. Jobs write to `output/slider_small_delta/paired_full/`.
The previous output directories remain read-only. The code expects the
archived `previous_full/plan.rds`, `uniform_full/plan.rds` and the uniform
run's `summary/replicates.rds` and `summary/loci_qc.csv` under
`output/slider_small_delta/`. Keep the GTEx files, PLINK and R libraries in the
locations recorded by the successful uniform run. No new package installation
is needed on that RCC setup.

## Design

- Refit all four methods on exactly the same X and y in each cell. The
  reference is additive SuSiE 1.0. SuSiE-MIX gives equal fixed weight to
  each retained SNP–coding column. The two Slider fits use the same 17 grid
  points with either equal mass or a fixed tissue-specific NPMLE.
- The NPMLE table includes 21 tissues. The pool excludes Kidney and the five
  sex-specific tissues excluded previously. Preserve the 377 previous
  non-Kidney assignments. Reassign the 23 former Kidney replicates by sampling
  uniformly with replacement from the 21 priors using an independent seed.
  Keep one prior across all conditions at a locus. The tissue label determines
  the NPMLE weights only. The label does not select donors or genotypes.
- Use all 400 original replicate draws of 500 donors. The number of causal
  SNPs ranges from one to four, with PVE targets of 10%, 20%, 30% and 40%.
  Cross these with true |δ| of 0, .05, .10, .20, .35, .50, .75 and 1.00.
  Within each common-magnitude cell the nonzero signs are assigned per
  causal variant and balanced across pairs of replicates. The original 12
  mixed-magnitude conditions remain separate from the curves.
- Cells 1–124 reproduce the uniform design. Cells 125–140 add strictly
  additive effects using the same genotypes, causal SNPs, effect signs,
  residuals and fitting seed as the corresponding .05 cell. The genetic
  component is rescaled to its target variance in every cell. If the genetic
  component cancels exactly in LD, all methods skip that phenotype together.
- The full design has 56,000 phenotypes and 224,000 planned fits. No fit
  is copied from the previous analysis. Intervals for method differences
  keep the 200 replicate pairs together. Calls at true zero measure false
  positive calls. There is no direction or sign accuracy at zero.

## Running and resuming

`preflight` checks the archived design, effect signs, genotype file metadata
and R environment. Workers verify locus QC and causal MAFs on loading
genotypes. Only `full` and `pilot` submit Slurm jobs. The optional pilot
uses two real loci, 18 phenotypes and 72 fits and writes to `paired_pilot`.
`test` uses synthetic genotype matrices in a temporary directory.

The default account is pi-dfreedman on caslake. The array runs up to 16
workers at once, each with one CPU, 24 GiB and 12 hours. Set `SD_PARALLEL`
or `SD_ACCOUNT` before submission if needed. With the default settings
an array of 400 workers is followed by a dependent report. Inspect with

```bash
out=output/slider_small_delta/paired_full
squeue -u "$USER"
find "$out" -name complete.rds | wc -l
tail -30 "$out"/report_*.log
```

Expect 400 complete files. After all jobs have stopped, repeat the same
`full` command to resume missing workers from five-cell checkpoints. Use
`Rscript --vanilla delta_paired/run.R report` to redo just the report.
Keep the extracted files unchanged during a run. A changed plan requires
a different `SD_OUT` parent.

## Main outputs under summary/

- `archived_uniform_checks.csv` checks the new additive, MIX and uniform
  results against the original 49,600 simulations. Inspect changes in
  CS counts, causal recoveries, coverage counts and PIPs before interpreting
  differences. `timing.csv` records all attempted phenotypes.
- `paired_power_coverage.csv` gives paired NPMLE minus uniform contrasts,
  and each method's contrast against additive SuSiE. `paired_delta_calls.csv`
  uses all simulated causal SNPs as the denominator at lfsr < .05 and .10.
- `npmle/figures/` and `uniform/figures/` contain the PVE plots with both
  priors analyzed on the same draws. Each also has a one-causal-SNP plot
  and a plot by sign that excludes zero. The separate arms include CSVs
  for additional purity thresholds. `replicates.rds` at the summary root
  uses method labels additive, mix, slider (NPMLE) and uniform.

## Why more credible sets pass

Read `purity_accounting.csv` for the count decomposition by truth scenario.
For each Slider prior, subtract the corresponding additive number of sets.
The net native difference equals the sum of three quantities.

1. `net_before_filter` is the difference in active, unique 95% sets before filtering.
2. `filter_contribution` is the change in that difference when both use
   minimum absolute correlation > .50 on raw dosage, holding each fitted
   membership fixed. `net_common_ld` is the sum of the first two terms.
3. `coding_contribution` is the remaining change when each method uses its
   own predictor coding. These arithmetic contrasts are descriptive.

Compare power and coverage under all three rules in `purity_pooled.csv`
and `purity_by_k_pve.csv`. Power is the fraction of true causal SNPs
contained in a retained CS. Coverage is the fraction of retained CSs
containing at least one causal SNP. Both can change when sets shrink.
SuSiE-MIX uses expanded coding columns and is excluded from this specific
membership audit. It remains in the main power and coverage comparisons.

An overlapping high-purity additive CS takes priority. A Slider set that
overlaps only low-purity additive sets is compared with its maximum-Jaccard
match. These are set-level counts, and multiple Slider sets can overlap
the same additive CS. The low-overlap columns count strict subsets, identical
membership, survival under raw LD, coverage and δ calls. The gross-gain
column without any call requires every retained Slider CS in that phenotype
to have δ lfsr ≥ .05. This differs from testing only the extra set.
