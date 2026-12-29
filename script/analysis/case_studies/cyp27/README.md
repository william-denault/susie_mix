# Run the single-SNP experiment

The package reads the existing current/manifest.rds and both frozen CYP4F11 fits on RCC. It does not modify those inputs. From the project root after transferring cyp27_v1.zip, use

```bash
cd /project2/mstephens/wdenault/susie_mix
unzip -n cyp27_v1.zip && sha256sum --quiet -c cyp27_v1/SHA256SUMS && sbatch cyp27_v1/run.sh
```

There is one job named cyp27. It uses the scan account and partition, one CPU, 24 GiB and a 12-hour limit. This is a requested limit. A second submission creates a new directory. Use the numeric job ID printed by sbatch to set JOB in your shell.

```bash
JOB=12345678
sacct -X -j "$JOB" -o JobID,JobName,State,ExitCode,Elapsed
tail -n 20 "cyp27_v1/run_$JOB.log"
ls -lh "summary/analysis/cyp27_v1_$JOB/"*.zip
```

The first archive in summary/analysis/cyp27_v1_JOBID is focus.zip. It contains both thyroid and adrenal gland under both priors. The final review.zip includes those four comparisons and all 25 other tissue groups. Use review.zip alone when complete. The archive contains only selected aggregate tables and provenance. If a job fails, keep the log. A partial output folder does not establish completion.

## Question and interventions

The GRCh38 primary SNP P is rs12985091 at 15,934,939, the index SNP S is rs60938236 at 15,917,047 and its partner B is rs56028435 at 15,941,423 on chromosome 19. P is fixed by identifier in all 27 groups, even when it is outside a reported CS. Full replays must reproduce the archived PIPs, alpha, delta, ELBO and CSs under each tissue prior before any paired comparison. Donor order, genotype counts, marker order and a marginal association diagnostic are checked. Both priors use the same design. All fits start cold with the original seed, settings and genotype eligibility rule. Effect estimates and variance parameters are re-estimated. No predictor is deleted.

| Model | Constraint |
|---|---|
| full | Original Slider |
| primary_fixed | Set delta to zero only at P across all components. All other eligible SNPs retain their original prior |
| all_fixed | Within-engine additive control, all deltas zero |
| primary_only | Only P can depart from additivity, if eligible |
| secondary_fixed and secondary_only | Block, or only allow, the full local set containing S or B in thyroid, adrenal gland, skin, lung and nerve. Small intestine uses the two tags as search targets |
| primary_ld_fixed | Block P and dosage proxies at r² at least 0.80 in those six groups. Skip if this mask would constrain a secondary or other thyroid target |
| other_fixed and other_only | Block, or only allow, the 23-member additional comparator corresponding to the original thyroid L1 |

Only available covariates can be constrained. Missing SNPs have blank PIPs. An already constrained P does not provide an intervention contrast. The within-engine additive control can differ from the archived standalone SuSiE 1.0 analysis. The previous primary_refit bundle blocks all members of the original primary CS. Its primary_fixed test is the same in thyroid and adrenal gland where that CS is a singleton. In small intestine it blocks multiple candidates. The earlier screen under secondary_refit varies which sets can be flexible and does not test fixing P alone.

## Read the results

1. Read contrasts.csv first. Each row compares full with primary_fixed for one tissue and prior. Full_s and fixed_s are marginal PIPs of S, even outside a CS. Full_s_lead and fixed_s_lead identify the highest-alpha SNP in the separate CS containing S. A surviving SNP can cease to lead. Full_s_mass and fixed_s_mass sum the component alpha on S and B including weights outside the CS. PIPs and component probabilities have different meanings.
2. Check p_in_fixed, full_p, fixed_p, fixed_proxy, third_fixed, fixed_partner, local_fixed, fixed_status and fixed_unfiltered. The result label is a screen. Do not call loss if a proxy takes over, a set merges, or P itself is lost. Inspect the component with maximum overlap and its lead. Check whether the primary departure migrates to a nearby allele. In thyroid follow the L1 comparator separately. In nerve B is the original local member and S is outside, so compare local_full with local_fixed.
3. Filters.csv separates native retained sets (purity strictly above 0.5), checked minima on the fitted columns for every native CS, raw dosage purity using the same metric across fits, and active deduplicated 95% sets before purity. Unfiltered.csv reports sizes and membership indicators. For large rejected sets raw minima may be failing upper bounds. A very broad set touching both tags is weak localization. It does not demonstrate persistence of the same association.
4. Inspect components.csv and tags.csv for ties, exact membership, proxies and model-specific probabilities. All_alpha_on_local uses every reference secondary member across the full component. Alpha_on_S counts only members also in the current CS. The association log BF is conditional on the other fitted effects. It is not a test for the shape of expression. Both tags denotes S and B together in a CS without P or the third thyroid comparator. Two_tags columns require P and S in distinct sets with no cross-membership, independently of lead ranking.
5. Evidence that primary flexibility matters is strongest when the distinct secondary set disappears under primary_fixed while P and the other thyroid signal remain, the partner and proxies fail to recover it, primary_only restores it relative to all_fixed and secondary_fixed retains it. Repeat under the other prior and common dosage purity. Retention after fixing P shows that this SNP alone is not required in this fit. Persistence only with free LD proxies is consistent with substitution. The adrenal S and B are constrained in the original fit. Neither their dosage nor a shared causal mechanism follows from these comparisons.
6. Fits.csv records iteration status for every model, including capped fits. Twice_ell_diff is twice the difference in the expected log likelihood (full minus primary_fixed). It has no calibrated chi-square reference here. Reference.csv includes the exact masks, overlap counts with thyroid and adrenal donors, and replay errors. The tissues share donors, the priors reuse the data and the examples were selected after inspection.

## Verification

From the susie_mix root, build into an unused destination using `python -B script/analysis/case_studies/cyp27/build.py my_run/cyp27_v1.zip`. The package reuses the primary_refit helpers, the frozen scan utilities and the paired simulation purity code. Run `Rscript --vanilla cyp27_v1/test.R` from the extracted parent to check the synthetic loss, persistence, perfect proxy, merger, missing-tag and archive cases. For local tests REFIT_SCAN can point to the absolute runtime/scan folder and CYP27_PYTHON to the Python executable. The tests use no GTEx donors.
