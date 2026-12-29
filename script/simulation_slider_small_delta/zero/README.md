# Matched additive controls for the uniform-prior simulation

This optional extension adds only true δ = 0. The earlier nonzero results
remain unchanged. Keep the original `delta_uniform/`, GTEx files and R libraries
in place, along with `output/slider_small_delta/uniform_full/` on RCC.

```bash
cd /project2/mstephens/wdenault/susie_mix
unzip delta_zero.zip
module load R/4.2.0
module load gsl
unset R_LIBS
export R_LIBS_USER="$HOME/R/frozen_slider_001_R42"
Rscript --vanilla delta_zero/run.R preflight &&
Rscript --vanilla delta_zero/run.R full
```

Preflight checks the original design, package versions, file metadata and
simulation code. Only `full` submits jobs. It requests up to 16 concurrent
workers, each with one CPU, 24 GiB and four hours, then a report job.
Use `SD_ACCOUNT` and `SD_PARALLEL` to override the original defaults.
The `test` command exercises four synthetic phenotypes and all three methods
in a temporary directory.

Each of the 400 original replicates contributes 16 conditions, crossing
one to four causal SNPs with 10%, 20%, 30% and 40% PVE. The worker reuses
the original GTEx locus, sample and SNP draws, effect signs, residual noise,
and the fit seed of the corresponding |δ| = 0.05 condition. It checks the
genotype counts, causal MAFs and effect draws against the original run.
The genetic signal uses standardized additive dosage and is rescaled to the
target PVE. The three methods retain their previous fitting priors.

Results go to `output/slider_small_delta/uniform_zero/summary/`. The raw
`replicates.rds` contains only the new cells (125–140). Exact cancellation
in LD is recorded in `timing.csv` and the affected phenotype is omitted for
all three methods. At δ = 0, a non-additivity call is a false positive.
The bundled `combine.R` runs after collection. It restricts all eight
magnitudes to the same available replicate, causal count and PVE combinations
and checks causal MAFs and effect signs. See `summary/matched/figures/` for
the pooled and one-causal-SNP PVE plots. The zero point in panel c estimates
the fraction of all additive causal SNPs recovered in a CS called non-additive.
The file `summary/matched/paired_change_from_zero.csv` gives the change in each
method's gain over additive SuSiE relative to its gain at true zero in percentage
points. The 95% Monte Carlo intervals keep replicate pairs together.

After all jobs have stopped, rerun `full` to submit only unfinished workers.
To rebuild the report without refitting, use
`Rscript --vanilla delta_zero/run.R report`.
