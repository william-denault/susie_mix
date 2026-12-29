# Does allowing a non-additive primary SNP uncover a secondary credible set?

## Midway commands

Upload only primary_gw_01.zip to /project2/mstephens/wdenault/susie_mix. Run the dispatcher on the login node. It submits the setup job, array and collector. A new tag creates a new directory in summary/analysis. Use a different tag for a new analysis.

```bash
cd /project2/mstephens/wdenault/susie_mix &&
ls -lh primary_gw_01.zip &&
unzip -tq primary_gw_01.zip &&
unzip -nq primary_gw_01.zip &&
sha256sum --quiet -c primary_gw_01/SHA256SUMS &&
bash primary_gw_01/submit.sh pilot pilot01 3
```

Monitor at any time, including after jobs leave squeue. The dispatcher looks up the job IDs itself.

```bash
bash primary_gw_01/submit.sh status pilot01
cat summary/analysis/primary_gw_01_pilot01/summary.md
```

The summary appears at collection. Require the pilot collector to finish COMPLETED with exit code 0:0 and review.zip to exist. Inspect its summary and the checks in benchmarks.csv. The pilot must match 24 historical core fits and recover the reciprocal TSKS event. The following gate checks the published pilot archive and the release fingerprint before requesting the census.

```bash
cd /project2/mstephens/wdenault/susie_mix &&
PILOT=summary/analysis/primary_gw_01_pilot01/review.zip &&
unzip -tq "$PILOT" &&
unzip -p "$PILOT" release.sha256 | cmp - primary_gw_01/SHA256SUMS &&
bash primary_gw_01/submit.sh census census01 24
```

```bash
bash primary_gw_01/submit.sh status census01
cat summary/analysis/primary_gw_01_census01/summary.md
head -n 10 summary/analysis/primary_gw_01_census01/rates.csv
```

After successful collection, sync only summary/analysis/primary_gw_01_census01/review.zip to the corresponding local directory. The review contains aggregate results. Keep it in the approved workspace. No genotypes, individual outcomes, original fit objects, individual identifiers, scratch files, library trees or checkpoints are exported.

## Scope and resource choices

| Mode | Pairs | Tasks | Use |
|---|---:|---:|---|
| pilot | 9 | 9 | Three historical cases and six deterministic examples across count strata. Do not estimate prevalence. |
| screen | 469 | 126 | Only regions with more retained NPMLE sets in the original scan, including 350 with one additive CS. |
| census | 22,126 | 900 | All comparable regions with an additive anchor, including 20,477 with exactly one. |

The census includes the screened pairs. Skip screen if running the census. For an earlier result restricted to existing gains, use `bash primary_gw_01/submit.sh screen screen01 12` after the pilot. Its rates are conditional on the observed count gain. The field named screen in frame.csv merely indicates at least two original NPMLE sets. The gain field in plan.csv controls selection for screen mode.

The final argument caps simultaneous workers. The launcher uses caslake and pi-dfreedman. Each worker requests one CPU, 24 GiB and 23 hours. With 24 workers the maximum simultaneous worker memory request is 576 GiB. These are limits, not runtime predictions. Setup and collection each request two hours. PLINK receives 18,432 MiB out of 24,576 MiB. Setup checks the archived manifest, covariates and three runtime fingerprints and uses the fixed R 4.2.0 libraries. It can install the bundled SuSiE 0.14.2 in a private directory if required. Separate workers never install packages.

## Recovery

Inspect status and the newest files in logs/. Each run keeps its submitted IDs and log patterns in jobs.tsv. Do not resubmit a new run with the old tag. Once the run has no active jobs, resume using the same tag.

```bash
bash primary_gw_01/submit.sh status census01
ls -lt summary/analysis/primary_gw_01_census01/logs | head
bash primary_gw_01/submit.sh resume census01 24
```

Resume skips completed tasks and reloads the last atomic per-region checkpoint in incomplete tasks. If an array is too large for your available quota, use `GW_BATCH=200 bash primary_gw_01/submit.sh resume census01 24` to submit just the next 200 unfinished tasks. Repeat after each batch until the collector is submitted. For one unusually slow region use GW_HOURS with a permitted walltime on resume. A failed input or replay check requires investigation. Never bypass it by editing the frozen manifest. Missing files or mismatched checksums stop publication. Repeated nonconvergence at the extended cap is retained as an analysis outcome and does not require resubmission.

## Prespecified comparisons

**Question.** Among gene–tissue pairs with exactly one high-purity additive SuSiE CS, how often can flexibility at its lead alone recover a distinct secondary CS, and does constraining that SNP alone in the full model remove that same CS? The unit is one pair, including pairs with no original Slider gain. An event establishes a dependency of the fitted result on the allowed coding in these samples. Independent causal variants, replication and a population mode of inheritance require other evidence.

**Denominator.** The frozen paired scan has 398,256 comparisons with matched sample sizes and SNP panels across 27 tissue groups. The main denominator is 20,477 with one retained additive CS. Of those, 350 originally had multiple NPMLE sets (311 had two), 170 of 350 reached the cap, and 308 had the additive lead in one set plus a disjoint set. Only 162 meet the last condition when even low-purity additive sets count as overlaps. These are scan summaries. They do not measure the intervention. An additional 1,649 multi-additive pairs have their own stratum. The 142 with zero additive sets and multiple NPMLE sets have no additive anchor and are excluded. No lfsr, PIP difference, LD, annotation or convergence screen is used to choose the main denominator.

**Anchor.** P is the lead of the original additive CS. Leads maximize within-component alpha. For the additional multi-set stratum choose the lead with highest marginal PIP among retained additive leads, breaking ties by original column then set name. Record ties and keep all original additive leads in distinct retained sets by injective matching. P remains the same physical SNP even when the full model favors a different SNP. Replacement or loss of P fails the exact-anchor definition. The thyroid CYP4F11 positive check for historical agreement uses rs12985091 separately, because the census anchor is rs3810427. The TSKS skin and adrenal CYP4F11 anchors match their historical targets.

**Inputs.** The frozen additive SuSiE 1.0 fits are read from results/GENE.rds. NPMLE and unimodal fits are read from slider_fit_npmle_unimod/current/METHOD/iteration_001/results. The manifest supplies frozen tissue priors and expression-cache locations. Donors, marker order, genotype counts, expression summaries and marginal P values are checked against the slider fits for refits. Old additive fits may lack donor identifiers, so sample size and the set of SNP IDs are checked and donor IDs compared when present. All counterfactual fits use identical reconstructed donors, expression, SNP order, seed 1, L=10, EM and genotype safeguards. Every constraint sets delta to zero in every component without deleting a column. Cold fits use tolerance 0.0001 and up to 1,000 iterations.

**Computation.** A genotype-count forced P cannot respond to this intervention. Keep such pairs in the all-pair denominator and identify them separately. An already converged full fit with fewer than two sets cannot satisfy the definition and stops without new fitting. Every other eligible census pair replays the original NPMLE fit at 100 iterations, verifying PIPs, alpha, delta, objective, sets and purity. Only capped full fits need a new cold fit with the higher limit. The census revisits original negatives, including the 11,595 capped one-additive pairs irrespective of their observed CS count. Eligible full fits with fewer than two retained sets, displaced anchors or no disjoint secondary candidate cannot satisfy the exact event. Inconclusive fits are explicit.

**Signal identity.** For each extended full NPMLE set T disjoint from all retained additive sets, fix its SNP membership and its physical lead S before evaluating the restrictions. In the positive arms require exactly one retained set touching T, containing S, distinct and disjoint from a retained P set. No anchor may be absorbed by T. In negative arms require no retained SNP of T anywhere and continued retention of the original additive leads. Component indices and a new lead nearby are insufficient. A region counts once even with multiple targets. Necessity and sufficiency must hold for the same T.

| Arm | Free SNPs among originally eligible SNPs | Expected for the reciprocal event |
|---|---|---|
| full | All | P and S separate |
| primary_fixed | All except P | P retained, T absent, fewer CSs than full |
| all_fixed | None | P retained, T absent |
| primary_only | P alone | P and S separate, more CSs than all_fixed |

The same-engine all_fixed comparison keeps the optimization and variance implementation matched. The four arms must converge. The main threshold is native minimum absolute correlation strictly above 0.50 in a nominal 95% CS. A loss of the secondary lead accompanied by another retained member of T fails this definition. No lower bound on the PIP change is imposed on the main count.

## Controls and interpretation

* Repeat the event check on the same targets with exhaustive common dosage purity above 0.50, and at 0.49 and 0.70. Large failing sets can stop at the first failing block. Test all deduplicated 95% sets before purity and flag overlap with any reported additive set. A diffuse rejected set encompassing P and S together is not a separately resolved target.
* Record r² between P and S and maximum r² of P to members of T. Check whether any retained variant in either negative arm tags S at r² ≥ 0.80. Separately constrain P and all its r² ≥ 0.80 proxies where that block misses T. Record the block size. If only P is in the block the test repeats primary_fixed. The 0.80 threshold is a sensitivity choice. No 0.20 gate is used, as TSKS has r² = 0.234.
* For each reciprocal hit, fix the full target set T in the otherwise unrestricted model and free only T in the all-additive model. Require persistence in the first and absence in the second for specificity. When T is forced throughout these are identities. Flag them and exclude them from the active-control robustness count.
* For reciprocal hits repeat the four core arms with the frozen unimodal prior at the identical NPMLE target. Also run standalone additive SuSiE with extended tolerance and cap, then disable only its null-variance check. This distinguishes dependence on the standalone variance rule, as seen in adrenal CYP4F11. The second prior and alternate purity results are sensitivity analyses on nominated targets. They do not estimate independent discovery rates. The pilot also runs extra controls on non-hits with testable targets.
* Flag ties, actual forward and reverse changes in S PIP, and association versus directional evidence separately. A positive PIP shift alone cannot establish a secondary CS. Primary and secondary SNP-level sign calls use lfsr below 0.05. No requirement of significance is placed on P or S. A fixed delta cannot establish additivity.

## What to read

Start with the one_additive row of rates.csv in a census. The principal fraction is reciprocal / regions, the confirmed fraction of all 20,477. eligible excludes forced primaries. evaluated counts eligible pairs with a determinate classification, including pairs stopped by the logical gates. tested counts completed reciprocal experiments. The upper bound allows every unresolved comparison to be positive. These bounds reflect incomplete classification, not sampling uncertainty. The study is a census of the frozen cohort with shared donors, LD and repeated genes. Do not treat the rows as independent Bernoulli trials.

* necessary and sufficient are separate region counts. reciprocal requires both on one target. screen_hit additionally requires a gain in the original scan and S as an original separate lead. one_original_no_gain measures what the original screen missed. one_excluding_case_genes excludes TSKS and CYP4F11.
* robust requires the reciprocal pattern under both priors with native and common dosage thresholds, active secondary controls in NPMLE, no high-LD substitute for S in the NPMLE negative arms, and no overlap with T in either standalone additive control using native or dosage purity. control_cap flags incomplete follow-up. strict_example additionally requires both S PIP changes of at least 0.20 and no separate prefilter target in the two NPMLE negative arms or overlap with any reported original additive set. These are secondary sensitivity criteria.
* primary_sign_measured counts hits where P leads a retained NPMLE set and has an available lead estimate. called_primary and called_secondary count hit regions with SNP lfsr below 0.05. primary_only_sign also requires an eligible S with lfsr at least 0.05 on a hit. Missing lead estimates do not establish a null effect.
* regions.csv gives one row per planned pair, original counts and status. events.csv gives one row per T, including non-hits. Use hit for the convergence-qualified flag. traces.csv contains the matching, CS sizes, SNP IDs, counts, PIPs and convergence diagnostics by arm. Empty cells denote checks that do not apply or were not run. flow.csv accounts for each gate. benchmarks.csv records the pilot controls. jobs.tsv, plan.csv and checksum records retain provenance.

## Local verification

Build from the project root with `python -B script/analysis/credible_sets/primary_gw_01/build.py NEW_DIRECTORY/primary_gw_01.zip`. The frozen frame generator frame.py is kept in the project. Rebuild it with a fresh numeric suffix if needed. From an extracted parent run `python3 -B primary_gw_01/test_collect.py` and, with the original libraries and REFIT_SCAN pointing at the frozen runtime/scan directory, `Rscript --vanilla primary_gw_01/test.R`. The tests use synthetic phenotypes and mocked outcomes.

