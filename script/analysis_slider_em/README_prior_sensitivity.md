# Prior sensitivity: Smooth-start iteration 001 versus minibatch iteration 025

Run `09_compare_prior_sensitivity.R` with RStudio **Source**, or:

```bash
Rscript --vanilla script/analysis_slider_em/09_compare_prior_sensitivity.R /project2/mstephens/wdenault/susie_mix
```

The settings at the top select these two independent saved runs:

| Side | Results root | Iteration |
| --- | --- | --- |
| A | `results_slide_prior_smooth_em_2026-11-19` | `001` |
| B | `results_slide_prior_em` | `025` |

Side A is the run initialized with 80% Smooth cell masses plus 20% uniform.
Iteration 001's fitted priors may already differ from that initialization.
Side B is the older minibatch run, not iteration 025 under the Smooth-run root.
Change `root_b` if your saved iteration 025 lives elsewhere. The script never
substitutes a latest iteration or different run if the requested files are absent.

No matching minibatch, stage or prior is required. Gene/tissue pairs are matched
across runs; SNP PIPs are aligned by biological SNP ID, independent of column
order. Component labels are exchangeable: the CS-overlap export contains every
cross-run CS pair, without assuming that effect 1 in A is effect 1 in B.

Only `ggplot2` is required beyond base R. The three code files to transfer are
the entry script, `prior_sensitivity_functions.R`, and `slider_em_utils.R`.
Existing 01--08 scripts and their summaries are not changed. No previous
summary generation, GTEx expression inputs, SuSiE package, or new fitting is needed.

## Outputs

Outputs are written under:

```text
/project2/mstephens/wdenault/susie_mix/summary_slider_em/prior_sensitivity_001_vs_025/
```

- `sensitivity_summary.csv`: overall and per-tissue CS/lead agreement, PIP
  sensitivity, prior total variation, and slider-posterior sensitivity.
- `pairs.csv`: one row per successfully extracted paired gene/tissue, including
  convergence, sample/SNP comparability, PIP correlations and changes, CS counts,
  lead-set agreement, one-CS lead distance, prior differences, variances and
  saved ELBOs. The difference is B minus A. Saved ELBO differences are descriptive
  variational-objective differences, not exact marginal likelihood differences
  or calibrated likelihood-ratio tests.
- `top_snps.csv`: the five largest absolute PIP changes per pair by default,
  including unchanged SNPs if fewer than five changed. All common SNPs contribute
  to `pairs.csv` metrics; this compact file is not a complete SNP export.
- `credible_sets.csv`: each run's retained CSs, members, lead, component index,
  and normalized 17-point slider posterior conditional on the SNP lying in that
  CS. Delta summaries include forced-additive assignments. They are not prior weights.
- `cs_overlaps.csv`: all cross-run CS pairs, their Jaccard overlap, leads,
  physical lead distance and posterior delta means. These are overlap diagnostics,
  not automatically matched independent effects.
- `priors_used.csv`: exact 17 weights from each paired saved fit, not a latest-prior
  CSV. `audit.csv` records the associated stage/batch and prior checksum when saved.
- `prior_curves.csv`: per-tissue, per-run mean/minimum/maximum of those priors over
  primary comparable pairs. There is one vote per gene/tissue, not per minibatch.
- `initial_prior_reference.csv`: the Smooth-run starting prior, if available.
  When `inputs/source_comparison.rds` is present, the script verifies the exact
  0.8 Smooth + 0.2/17 construction before labeling it that way.
- `input_inventory.csv`: both file inventories and unpaired genes. Missing
  tissues, invalid files, partial checkpoints and excluded fits appear in `audit.csv`.
- `prior_sensitivity.rds`: all compact tables, settings and input metadata.
- PNG and PDF figures: `priors_used`, `maximum_pip`, `cs_counts`, `slider_posterior`,
  and `pip_changes` (when the corresponding data exist).

The prior figure shows each run's mean actual prior and its within-run minimum
to maximum range. The shading is **not a confidence interval**. The saved starting
prior is a grey dotted reference. Dots mark probabilities below `plot_zero_tol`
(default 1e-6); triangles mark the rest. Numeric probabilities are never rounded
to zero. Posterior scatter plots average conditional delta posteriors equally
across the retained CSs in each fit; a zero-CS fit has no such mean, not zero.

## Comparability and scope

All tissues and all reported CSs are included by default, without a P-value filter.
Completed iteration-capped fits remain included with convergence flags. Set
`converged_only = TRUE` or `cs_purity_min = 0.5` to apply the same restriction to
both runs. CS purity uses >=; missing purity is excluded only when that filter is on.

Primary summaries and plots use pairs with identical SNP sets and compatible
sample metadata: either matching sample IDs (order may differ) or equal sample
counts when IDs are unavailable. Those two cases remain separately labeled.
Pairs with mismatched or unknown samples/SNP sets remain in the tables for audit;
PIP diagnostics then refer only to their intersecting SNPs. Sample mismatches
are distinct from different minibatches, which never exclude a pair.

This assesses robustness across two saved fitting runs. Their fitted variances,
warm starts, local optima and stopping histories can differ along with the priors.
It does not isolate a causal effect of changing only the prior, and it does not
perform the separate frozen-per-effect-likelihood reoptimization discussed in chat.

For gene i, effect l, tissue t, and slider value j, that separate proposed score
would be `S_t(pi_t) = sum_{i,l} log(sum_j pi_{tj} M_{iltj})`, using a common fixed
matrix for every candidate prior within a tissue. It is a conditional-effect
surrogate, not the full multi-effect marginal likelihood. This script reads
posterior fits instead of inventing those unsaved likelihood matrices.

## Restart and preservation

Every gene has a compact analysis checkpoint. Rerunning Source resumes compatible
checkpoints and rewrites only reports in the dedicated output directory. The
input result roots cannot be selected as output destinations. All input fits,
priors, EM checkpoints and prior summaries remain read-only.

Cache validity includes input paths/size/mtime, iteration identifiers, relevant
analysis settings, gene-index metadata and helper-code checksums. The default
publishes partial tables every 250 genes. Newly present files are discovered on
the next run; metadata describes the selected file snapshot, not a certificate
that an entire RCC iteration is complete. Run one analysis writer per output
directory. If an interrupted run already wrote plots, those plots represent the
last completed plotting step; use the RDS completion metadata for current tables.

## Validation

```bash
Rscript --vanilla script/analysis_slider_em/tests/test_prior_sensitivity.R
```

The synthetic tests exercise both indexed and legacy formats, unequal batches,
reordered SNPs, changed leads, missing and invalid fits, zero CSs, sample mismatch,
iteration-capped fits, cache reuse/invalidation and wrong iteration tags. Input
hashes verify that analysis leaves fits unchanged. Actual RCC results have not
been generated locally because these two production result directories are absent.
