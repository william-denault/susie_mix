# Uniform-prior fine-mapping simulations with GTEx LD

## Launch on RCC

Transfer `delta_uniform.zip` to the project root. Run the following once.

```bash
cd /project2/mstephens/wdenault/susie_mix
unzip delta_uniform.zip
module load R/4.2.0
module load gsl
unset R_LIBS
export R_LIBS_USER="$HOME/R/frozen_slider_001_R42"
Rscript --vanilla delta_uniform/run.R preflight &&
Rscript --vanilla delta_uniform/run.R full
```

Preflight verifies the inputs, libraries, design and earlier reference, if present.
Only `pilot` and `full` submit jobs. For a short GTEx check, replace `full` with
`pilot` for two loci, nine conditions per locus and 54 planned fits. The pilot
has separate output. The `test` command uses synthetic genotypes locally.

The full run uses 400 one-CPU workers, up to 16 simultaneously, then a report job.
Each worker requests 24 GiB and 12 hours on caslake. Defaults are
`SD_ACCOUNT=pi-dfreedman` and `SD_PARALLEL=16`. The previous run suggests
about 414 CPU-hours, or 26 hours with 16 fully occupied workers. Queue delays,
locus size and changes in fitting time will affect elapsed time.

Use the existing GTEx v8 inputs, PLINK and annotation in
`/project2/mstephens/gtex` and the same data.table and susieRSlidePrior 0.3.0
installation as the previous run. The loader searches the earlier RCC private
library for susieR 0.14.2 before attempting an offline installation under
`delta_uniform/library`. The included package source and license come from
stephenslab/susieR v0.14.2, commit 38596396f3cd35a4e33ac6c11dd4503963972431.
Keep the extracted directory and earlier analysis libraries in place until all jobs finish.

## Design and priors

Each replicate samples 500 donors and a GTEx gene region within 500 kb on
either side of its TSS. Simulations use 1–4 causal SNPs with at least five
donors in each genotype class. All three methods fit the same phenotypes
with up to 10 components. PVE targets are 10%, 20%, 30% and 40%.

- The 112 common-magnitude conditions cross the four causal counts and four
  PVEs with |δ| of 0.05, 0.10, 0.20, 0.35, 0.50, 0.75 and 1.00. Each SNP has
  its own sign, balanced across consecutive pairs of replicates. The phenotype
  uses standardized G + δ I(G = 1). For the counted allele, +1 is dominant
  and −1 is recessive. All true effects have nonzero δ.
- The original 12 mixed conditions draw distinct magnitudes from 0.05 through
  0.50 at K = 2, 3 or 4. This preserves the earlier 92 cells and seeds.
  The new 32 conditions have IDs 93–124. In total, 49,600 phenotypes and
  148,800 fits are planned. Exact cancellation of the genetic signal in LD
  causes a shared omission recorded in timing.csv.
- Additive SuSiE 1.0 is the reference. Slider gives each point in the grid
  from −1 to 1 in steps of 0.125 probability 1/17, including zero. True
  simulated values are never rounded. As before, sparse predictors with
  insufficient genotype support are restricted to additive coding.
- SuSiE-MIX assigns equal fixed weight to each retained SNP–coding pair
  (additive, dominant or recessive). For SNPs supporting all three codings,
  each has probability 1/3 conditional on that SNP. Filtering can change
  total mass per SNP. This reproduces the previous simulation's MIX prior
  and uses no EM update of coding weights. The fits check both methods' priors.

## Results and checks

The new output is `output/slider_small_delta/uniform_full/`. Inspect
`design.csv`, `slider_prior.csv` and `sessionInfo.txt` for run settings.
The collector writes `summary/replicates.rds`, pooled and stratified CSVs,
`power_coverage.pdf`, and a `figures/` subdirectory with results by causal
count, PVE and true sign. The signed PVE plot uses dashed lines for δ < 0.

Power counts causal SNPs recovered by a 95% credible set with purity > 0.50.
Coverage counts retained sets containing at least one causal SNP. Detection
counts recovered causal SNPs in a set passing the δ lfsr threshold (0.05 or
0.10) among all causal SNPs. Additional tables report SNP-level sign accuracy,
higher purity cutoffs, and paired differences with replicate-pair intervals.

By default the launcher checks `output/slider_small_delta/previous_full` if
present. It reads the previous plan, summary/replicates.rds and summary/loci_qc.csv.
Workers check genotype counts, causal MAFs and sampled effects before fitting.
The collector compares the common 92 conditions in `summary/paired_vs_previous.csv`
and checks the two unchanged fits in `summary/control_checks.csv`. Investigate
any discrepancies before attributing a change to the Slider prior. Set
`SD_PREVIOUS` to another previous-run directory if needed. An explicitly
empty `SD_PREVIOUS` disables the comparison.

If a worker fails, inspect the logs and rerun the same `full` command once
the array has finished. The launcher resumes missing workers from saved blocks
when the plan matches. To rebuild only the report, run
`Rscript --vanilla delta_uniform/run.R report output/slider_small_delta/uniform_full`.
Use a new `SD_OUT` parent directory for a different design.
