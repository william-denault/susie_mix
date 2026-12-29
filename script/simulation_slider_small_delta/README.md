# GTEx LD simulations for small departures from additivity

For the complete four-method paired rerun with Kidney excluded, see
[paired/README.md](paired/README.md). Build its RCC archive with
`python script/simulation_slider_small_delta/paired/build.py` from the repository root.

For the seven-magnitude uniform-prior rerun, see [README_uniform.md](README_uniform.md).
Build its RCC archive from the repository root with
`python script/simulation_slider_small_delta/build_uniform.py`.
The extracted launcher selects `uniform` automatically. The source launcher
accepts `Rscript --vanilla script/simulation_slider_small_delta/run.R preflight uniform`.

For an existing uniform run, see [matched additive controls](zero/README.md).
Build the separate extension with
`python script/simulation_slider_small_delta/zero/build.py` from the project root.

**Question.** When every causal SNP has a small nonzero delta, does marginalizing
over the fitted NPMLE prior improve the probability of recovering the causal
SNP while preserving empirical coverage of 95% credible sets?

## Run on RCC

Upload `archive/bundles/small_delta_rcc.zip` into the susie_mix project root. These commands
extract it in a new directory and leave the earlier small_delta folder intact.

```bash
cd /project2/mstephens/wdenault/susie_mix
unzip small_delta_rcc.zip
module load R/4.2.0
module load gsl
Rscript --vanilla small_delta_rcc/run.R preflight &&
Rscript --vanilla small_delta_rcc/run.R pilot
```

The preflight reads the gene annotation, checks inputs, versions and design,
and submits no jobs. The pilot submits two independent Slurm array tasks
and a dependent report. It runs five conditions in each of two GTEx regions.
Check output/slider_small_delta/previous_pilot/summary/timing.csv and the
report log. Its runtime projection is approximate. Do not interpret pilot
power estimates. Launch the complete experiment after the pilot finishes.

```bash
Rscript --vanilla small_delta_rcc/run.R full
```

This submits 400 tasks, with up to 16 concurrent workers by default and one
collector. Each task requests one CPU, 24 GiB and 12 hours, reads the real
GTEx genotypes once and processes one replicate. The default account is
pi-dfreedman on caslake. Use SD_ACCOUNT and SD_PARALLEL to change these.
Use the regular R/4.2.0 modules plus the GTEx scan's susieRSlidePrior 0.3.0
library and data.table. The loader searches the scan library markers and
the existing RCC project libraries. SUSIER_LIBRARY and SLIDER_R_LIBRARY
can point to their parent R library directories.

Before installation the launcher checks the Slider imports and data.table
in fresh R processes. It first tries the scan library with the R module,
then the frozen analysis library in both orders, then the current R paths.
It prints the selected ggplot2 and scales versions and paths. This isolates
the scan from incompatible packages in ~/R/x86_64-pc-linux-gnu-library/4.2.
Set SUSIE_ANALYSIS_R_LIBRARY if the frozen library is somewhere other than
~/R/frozen_slider_001_R42. The installer and workers use the tested paths.

When the exact additive package is missing, preflight installs the bundled
pure-R source of susieR 0.14.2 into a private library under the extracted
folder. No CRAN connection or changes to your usual R library are needed.
Pilot, full and test can do this too. Workers reuse the submitter's saved
library paths and never attempt installation. Keep that directory in place.
The source archive contains the R code, namespace, description and license
files from stephenslab/susieR tag v0.14.2, commit
38596396f3cd35a4e33ac6c11dd4503963972431. All required package imports
are also dependencies of the original Slider installation.

GTEx v8 PLINK files and the GRCh38 release 103 annotation are expected in
/project2/mstephens/gtex. Set SUSIE_MIX_GTEX_DIR and SUSIE_MIX_PLINK for
other paths. The ZIP includes the project gene list and the 22 NPMLE priors.
Workers keep individual genotype data in a private temporary directory and
remove the PLINK extraction after loading. No donor-level data enter reports.

## Design

- The earlier 500-person simulation design is the default. Draw 400 independent
  gene regions with replacement, using seeds 1000001 through 1000400 and a
  500 kb window on either side of the TSS. Each region uses 500 sampled
  donors without replacement. Filter biallelic autosomal SNPs, remove
  duplicated IDs, missing genotypes and invariant variants, require cohort
  MAF > 5% and HWE P >= 1e-8, and orient toward the cohort minor allele.
  After donor sampling keep variable dosages with at least five counted
  alleles. A causal SNP must have at least five donors in every genotype class.
- Use one to four distinct causal SNPs without pruning LD. For each causal
  count and PVE of 10%, 20%, 30% or 40%, simulate all five common magnitudes
  0.05, 0.10, 0.20, 0.35 and 0.50. At K = 2, 3 and 4 add a mixed configuration
  with K different magnitudes sampled without replacement. No simulated
  causal effect is additive. This gives 92 phenotypes per replicate, 36,800
  planned data sets and 110,400 fits across three models.
- Use independent beta and delta signs. Mirror delta signs across successive
  pairs of seeds to balance signs at each magnitude. Hold SNPs, beta signs,
  delta signs, donors, prior and error draw fixed across comparable settings.
  With genotype g, the predictor is g + delta * I(g = 1). Center and divide each
  causal predictor by its sample standard deviation, sum with the beta signs
  and scale the genetic score to sample variance PVE. Add Gaussian noise
  with variance 1 - PVE. Exact cancellations from LD are logged and excluded
  for all methods. There is no rank transformation of these Gaussian outcomes.
- For each replicate draw one tissue uniformly from the 22 supplied NPMLE
  priors, excluding ovary, prostate, testis, uterus and vagina. This draws a
  prior, not a tissue-specific donor subset. The 17 grid points remain fixed
  at steps of 0.125, with mass at zero. Simulate the exact requested deltas
  even when they fall between grid points. The unimodal prior is not used.
- Fit additive SuSiE (the manuscript's SuSiE 1.0 comparator), Slider with
  fixed NPMLE weights, and SuSiE-MIX with a uniform prior over retained
  additive, recessive and dominant predictors. No method sees the truth.
  Default fits follow the previous simulation using standardization and
  optim, ten components, tol 1e-3 and max_iter 1000. For a separate sensitivity
  run using the GTEx-style unscaled predictors, EM and tol 1e-5, append
  `gtex` after `pilot` or `full`. This can be slower. The optional profile
  has its own output directory. It uses the same Gaussian simulations.
- Use a strict minimum absolute correlation above 0.5, as in the GTEx count
  comparison. For large sets, first screen 100 predictors, then verify all
  pairs of every surviving set in blocks, in each method's fitted coding.
  MIX sets collapse to biological SNPs after the purity calculation.
  Reapply 0.60, 0.70, 0.80, 0.90, 0.95 and 0.99 to the same fits.

## Interpret the output

Read output/slider_small_delta/previous_full/summary. The first three files
answer the main question.

1. **power_coverage.pdf** shows CS power, coverage, paired power differences
   and CS-level detection of non-additivity by true magnitude. The graph pools
   common-magnitude conditions. The mixed conditions are in the tables.
2. **pooled.csv** and **by_causal_count_and_pve.csv** give pooled ratios and
   paired differences from SuSiE on a 0 to 1 scale for rates. At purity_gt =
   0.5, compare power and coverage together. Power counts each true SNP in
   the union of reported CSs once. A missed signal contributes zero and stays
   in the denominator. Coverage counts reported sets containing one or more
   true causal SNPs divided by all reported sets. No sets means undefined
   coverage. Other metrics include SNP-level power and FDP at PIP >= 0.80,
   mean CS size and mean purity.
3. **delta_detection.csv** counts all nonzero causal effects as the denominator.
   cs_detected_pct gives the percentage recovered in a CS passing the delta
   lfsr threshold. snp_detected_pct additionally measures the separate
   SNP-level criterion at the recovered true SNP. snp_correct_pct requires
   correct sign. snp_sign_accuracy_pct conditions on a SNP call.
   cs_detected_given_recovery_pct instead conditions on CS recovery.
   All results use strict cutoffs of 0.05 and 0.10. Zero posterior mass
   belongs to the sign error probability. For a SNP in multiple CSs, choose
   the containing component with highest alpha at that SNP before looking at
   lfsr. A CS can contain multiple causal SNPs. cs_called_single_truth
   counts calls in sets containing one causal SNP. Use SNP-level sign accuracy
   when the causal variants in a set can have different delta signs.
4. **delta_by_sign.csv** and **delta_by_causal_count_and_pve.csv** break out the
   same quantities. Within each scenario, gained and lost compare recovery of
   the exact same causal SNP by Slider and SuSiE. gained_without_cs_call
   counts Slider-only recoveries with CS lfsr at or above the cutoff.
   uncalled_gain_minus_all_loss_pp subtracts *all* losses from those gains
   and divides by all true SNPs, in percentage points. This conservative
   descriptive contrast avoids defining separate evaluation sets for each
   method based on an observed call.
5. **timing.csv**, **loci_qc.csv** and **replicates.rds** support audit and
   reanalysis. The RDS holds per-fit counts and per-causal-SNP outcomes.

The 95% Monte Carlo intervals use a paired ratio linearization with the
two complementary-sign replicates in each block. This also preserves
dependence across K, PVE and magnitude. An interval spanning zero for the
coverage difference does not demonstrate equivalence. Assess the absolute
coverage against 0.95 and the possible loss relative to SuSiE. The design
contains no true additive causal effects and cannot estimate the false-call
rate for additive effects.

## Resume and reproduce

Keep the files in place until collection. Workers checkpoint every eight
phenotypes. After a failure, review logs and rerun the identical pilot or full
command once the previous array stops. Only incomplete replicates are
resubmitted. The collector refuses incomplete arrays. Set SD_OUT to a new
path for a changed design. To regenerate summaries for a completed run use

```bash
Rscript --vanilla small_delta_rcc/run.R report output/slider_small_delta/previous_full
```

The following optional checks use simulated inputs and do not submit jobs.

```bash
Rscript --vanilla small_delta_rcc/tests/test_design.R
Rscript --vanilla small_delta_rcc/tests/test_fit_models.R
Rscript --vanilla small_delta_rcc/run.R test
```
