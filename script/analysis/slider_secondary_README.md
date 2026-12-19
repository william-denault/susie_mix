# Does accounting for one non-additive signal uncover a second eQTL?

Run in R from the existing susie_mix root on RCC. Place slider_secondary.zip there.

```r
setwd("/project2/mstephens/wdenault/susie_mix")
unzip("slider_secondary.zip")
source("slider_secondary/run.R")
```

Sourcing runs the descriptive analysis. It submits no jobs. It uses the two
original slider_fit_npmle_unimod/summaries/{npmle,unimodal}/delta_summary.rds
files to complete the replicated CS rates for lfsr < 0.10, calculate the
1-to-1 control comparison and redraw S37. No refitting is needed for these
steps. Results go in output/slider_secondary_signals. Look at
agreement_panel_rates.csv, agreement_enrichment.pdf, paired_calls.csv,
controls.csv and pairs.csv. To update other figures locally, copy the two
score_inputs/*.csv files to output/figure_manuscript/score_inputs on the
laptop. These exports contain CS summaries only.

The equivalent command-line run is
`Rscript --vanilla slider_secondary/run.R scores`. It stops if either RDS is
missing. Sourcing with missing RDS files instead replays the available
comparisons under output/slider_secondary_signals/local. You can reproduce
this step on any laptop with base R using
`Rscript --vanilla slider_secondary/run.R local`. The bundled tables already
contain these results. The archive includes no individual genotypes or expression.

## Test the mechanism with restricted fits

After sourcing, start the small pilot first.

```r
pilot <- secondary_refit("pilot")
# After the collector finishes
read.csv(file.path(pilot, "refits.csv"))
```

This submits one Slurm worker and a collector for SULT1C2 in breast under
both priors. After the pilot, run the full comparison in the same way.

```r
full <- secondary_refit("full")
# After collection
s <- read.csv(file.path(full, "summary.csv"))
subset(s, scope %in% c("all", "strict_subset"))
```

Alternatively run `Rscript --vanilla slider_secondary/run.R pilot` or
`Rscript --vanilla slider_secondary/run.R full`. The refits use the included
pairs.csv independently of the saved-score analysis. A new directory below
output/slider_secondary_refit is printed on each submission. The full array
uses 32 tasks, at most eight simultaneously, one CPU and 24 GiB per task,
with a 12-hour limit. Tune shards and parallel_jobs in secondary_refit().
Jobs use pi-dfreedman and caslake and load the existing R 4.2.0 scan environment.
The full job runs four fits for each of 600 prior-specific targets across
302 distinct gene-tissue pairs and 222 genes. It needs the original current/
manifest, completed scan, per-gene fit files, frozen runtime, expression cache,
PLINK and GTEx genotypes. The supplied helper only reads the original inputs.
Do not move the project during the run. The collector checks for missing
targets and will not publish a complete summary if a worker failed.
For an interrupted shard, use the printed run directory in a shell, e.g.
`sbatch --account=pi-dfreedman --partition=caslake --qos=caslake --mem=24G --time=12:00:00 --array=1 OUT/run.sh worker`
from the same project root, replacing OUT and the array index with the
corresponding run directory and failed index. Completed gene files are reused.
After all tasks finish, `sr_collect("OUT")` in the sourced R session rebuilds
the summary.

## Read the tables

- The high-purity cutoff is strictly greater than 0.5. The comparison index
  stores the Fig. 2d one-to-one matches. Matching maximizes the number of
  overlapping pairs, then total SNP Jaccard. Every region is a gene in one
  tissue. The two priors use the same data and provide sensitivity analyses.
- Replicated (R) means a matched Slider CS. It need not be the largest signal.
  Additional (A) includes unmatched Slider sets where the high-purity count
  increased, except New. New requires no high-purity SuSiE CS and no shared
  SNP with any SuSiE CS, including low-purity sets. Many Additional CSs have
  no R partner. See census.csv. The mechanism can be checked directly only
  when a partner exists.
- all_additional_with_partner.csv counts each A once. In complex regions, R
  passes if any replicated CS passes. paired_calls.csv uses the unambiguous
  one-SuSiE to two-Slider subset with one R and one A. It counts each such
  region once at each strict CS-level delta lfsr threshold. These scores are
  already complete locally. No threshold on a lead SNP substitutes for a CS
  score. A high lfsr does not establish additivity.
- no_susie_overlap excludes A if it shares any SNP with any SuSiE CS.
  both_zero_forced_mass requires no CS posterior weight at variants with
  delta fixed to zero by genotype counts. no_overlap_and_both_free combines
  these two restrictions. Zero SNP overlap does not exclude LD.
- controls.csv compares R calls in 1-to-2 regions with matched 1-to-1 regions.
  Standardization weights control rates by the 1-to-2 distribution of
  -log10(minimum marginal additive P) using cut points 10, 20, 40, 60 and
  100, with or without tissue. strata.csv gives the counts. When a stratum
  lacks controls, it contributes to neither rate. These comparisons help
  assess power differences and do not identify a causal mechanism.
- The original matches can be rebuilt with script/figure_manuscript/02_agreement.R
  in the full repository, then script/analysis/slider_secondary_signals.R.
  comparison_index.rds stores the resulting assignments and annotations.
  The RCC join checks gene, tissue, component, purity, available SNP and
  prior identifiers, every known threshold classification and exact scores.

## What would support the hypothesis?

The four cold starts use the same SNPs, samples, phenotype and tissue prior.
The full fit allows delta at every eligible SNP and must reproduce the saved
PIPs and final objective. The additive control fixes delta to zero everywhere
in the same Slider engine. The R-only fit allows delta only on SNPs in R.
The reverse control allows delta only on SNPs in A. Existing genotype-count
safeguards apply to every fit. The two restricted fits use original CS
membership, so changes of component number cannot swap the biological labels.

In summary.csv, start with the "any" rows to avoid selecting on the result.
The 0.05 and 0.10 rows restrict to pairs where R alone passes. Eligible pairs
have disjoint R and A, at least one estimable R SNP, and a matched R without
any high-purity overlap of A in the additive control. "rescued" requires the
R-only fit to recover both CSs by one-to-one SNP overlap with all variants
in the refitted A set coded additively. "strict_recovery" also requires both
original leads in their recovered sets, an estimable A SNP and a reverse
control that preserves R but has no overlap with A. "strict_subset" requires
no original A overlap with any SuSiE set, no forced SNP in either target
and lead dosage r-squared below 0.2. These restrictions are sensitivity checks.

Inspect a_pip_gain, lead_r2 and the Jaccard indices in refits.csv. Small
PIP changes near a purity threshold or high LD merit particular caution.
Expected log likelihood is a descriptive measure of fit. The same data were
used for selecting and refitting these signals. Recovery supports a mechanism
within this model and cannot establish independent causal variants or prove
that the secondary effect is exactly additive.
