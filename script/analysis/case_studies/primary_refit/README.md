# Does the primary association affect recovery of a second credible set?

Upload primary_refit.zip to /project2/mstephens/wdenault/susie_mix. From that directory run

    unzip -n primary_refit.zip
    sha256sum --quiet -c primary_refit/SHA256SUMS && sbatch primary_refit/run.sh
    sbatch primary_refit/run.sh subsample 20

The first job is the paired constrained refit. The second is an optional, separate sample-size experiment. The jobs share the scan and its existing R installation. If susieR 0.14.2 needs the private offline fallback, wait until the first job has loaded the packages before starting the second. Each job requests one core, 24 GiB and a four-hour limit. The optional run does one reference replay and four fits per draw. These are resource requests, not measured runtimes.

Read primary_refit/run_JOBID.log. Each successful job prints the path of its own review.zip. The files are in summary/analysis/primary_refit_main_JOBID/ and summary/analysis/primary_refit_subsample_JOBID/. Sync both archives with their containing folders or rename them to keep their identities. The whitelist excludes donor IDs, genotypes, phenotypes and fitted objects. Original scans stay in place.

## What changes

For CYP4F11 in thyroid and adrenal gland, TSKS in skin and KANK3 in testis, P is the saved high-purity Slider set containing the prespecified primary SNP. S is the distinct set containing the secondary SNP. The exact GRCh38 identifiers include the counted allele and are in targets.csv. P is the focal replicated association. Component order and strength can change. For thyroid P is L2 and S is L3. The third association O is the original L1. KANK3 has a tied lead, so P includes the entire 25-SNP set. TSKS has two nearby singleton sets.

The checks also cover lung, skin and nerve at CYP4F11. S there denotes the whole local set containing at least one of the two thyroid secondary SNPs. Only the partner belongs to S in nerve. In small intestine P is the main interest. S consists of the available thyroid secondary tags as a search target. There is no saved secondary set in that tissue. The mechanism flags are blank outside the four main comparisons.

For each gene the job uses the frozen scan, original PLINK extraction, count normalization, sample and SNP order, genotype counts, tissue prior and saved iteration budget. It checks the input fingerprints and the saved marginal association diagnostic. The unrestricted cold fit must reproduce the saved SNP PIPs, component probabilities, delta estimates, sets, purity and final ELBO within numerical tolerance before interpreting the restrictions. Every fit starts anew. No SNP is deleted. The only intervention within Slider is changing which SNPs must use a point mass at delta zero across all components. The original minimum genotype count rule always applies.

| Model | SNPs allowed a nonzero delta |
|---|---|
| full | All eligible SNPs |
| primary_fixed | All eligible SNPs outside P |
| primary_only | Only eligible members of P |
| all_fixed | None, using the Slider engine |
| secondary_only | Only eligible members of S |
| secondary_fixed | All eligible SNPs outside S |
| primary_ld_fixed | Exclude P and every SNP with dosage r² ≥ 0.8 to any P member. Omit this model if the mask touches S or O. |
| other_only and other_fixed | Thyroid only. Allow only O, or exclude O. |
| susie_1_0 | Separately fitted additive SuSiE 0.14.2 using the September workhorse on the same donors and SNPs |

The last comparator uses L=10, EM, unstandardized genotypes, 95% sets, min_abs_corr=0, tol=0.001 and max_iter=100. Its result is copied into both prior panels for matching. There are eight distinct SuSiE fits and up to 116 Slider fits in the main job. The KANK3 comparison bypasses the failed historical additive file. The all_fixed model isolates the constraint from differences in implementation or numerical settings.

## Reading the results

Start with contrasts.csv for the four main rows per prior. Compare the secondary PIP and distinct-set recovery in fits.csv. The strongest pattern would be loss of the secondary on fixing P, retention of P, recovery of the secondary when only P is flexible, and persistence when S itself is fixed. Check the LD sensitivity and both priors. A failure to recover P itself makes loss of S ambiguous. The reverse control has limited information when few S SNPs are eligible. The adrenal lead has only four counted-allele homozygotes and is already fixed to zero.

- Both and distinct_tags in fits.csv require separate high-purity sets with no cross-membership of the opposite target. The former uses any overlap with P and S. The latter tracks the exact primary and secondary SNPs. Distinct_partner checks the other thyroid SNP. Pair_together checks both thyroid tags in one set away from P. Three_distinct requires separate P, S and O sets in thyroid. The columns p and s also report any overlap, including a merged set.
- The sufficient and required flags in contrasts.csv are operational summaries within the tested fits. Sufficient requires primary retention without a separate pair under all_fixed and a pair under primary_only. Required compares full against primary_fixed while requiring primary retention. The strict_pattern flag also requires estimable P, loss of any S overlap under all_fixed and primary_fixed, exact tags under full, primary_only and secondary_fixed, failure of secondary_only to recover both sets and, for thyroid, three distinct sets in full and primary_only. Inspect the LD control separately. A false flag can reflect substitution by a proxy.
- Filters.csv separates native purity >0.50, a common dosage minimum absolute correlation >0.50 and active deduplicated 95% sets before purity filtering. Compare the same models across the three definitions. A change only at the filter supports improved localization. A change before filtering indicates a difference in set recovery. Unfiltered.csv gives set sizes and membership. For rejected sets with over 300 SNPs the indicated minimum may be an upper bound that already proves failure.
- Components.csv includes fine-mapping probabilities, ties, per-component and lead log Bayes factors, CS lfsr, forced mass and overlap. The component log BF averages over the full predictor prior. It is not evidence specific to delta. The fit score is twice the difference in expected log likelihood computed from final ELBO plus the sum of KL terms. There is no calibrated likelihood-ratio p-value.
- Tags.csv and cyp_all_tissues.csv report marginal PIPs even outside returned sets. The latter covers each of 27 saved CYP4F11 tissues for both priors. The shared_n and shared_n2 columns count donors and counted-allele homozygotes that also contributed to thyroid or adrenal gland. Delta and lfsr are conditional on the highest-alpha returned component containing that SNP, blank for forced SNPs or absent membership. A filtered-out SNP has no PIP. Targets.csv in the output stores the original sets, mask checks and replay errors.
- The selected loci and target sets were identified on these same data. Changes are conditional diagnostics of these fits. Broad overlapping sets, shared donors and LD limit causal and cross-tissue interpretation.

## Optional size sensitivity

For each draw the job samples 115 and 141 nested donors without replacement from thyroid. It reruns both normalization steps, the sex adjustment, tissue genotype filters, additive SuSiE and full NPMLE Slider. The original thyroid prior and global genotype coding are held fixed. Subsample_summary.csv contains counts per tag. Use the primary row once per n for shared_pair counts. A shared pair requires separate high-purity sets for P's lead and at least one of the two thyroid S SNPs. The paired denominator includes tag-specific QC losses. Draws failing sample or phenotype QC are recorded separately. Subsample_draws.csv records PIPs, genotype counts, forced status and detection for each model. Replicates can share donors. This measures sensitivity within thyroid, without assuming that the same effect must exist in small intestine or adrenal gland.

## Reproduction

From the project root run python -B script/analysis/case_studies/primary_refit/build.py with a fresh destination ZIP path. The build collects unchanged functions from the KANK3 additive refit, case LBF export, scan panel readers, paired simulation purity audit and secondary-refit masking code. Run Rscript --vanilla primary_refit/test.R from the unpacked parent with the scan runtime available. The local synthetic tests can use REFIT_SCAN for the absolute path of slider_fit_npmle_unimod/runtime/scan. The separate source test test_subsample.R covers missing tags and merged sets. The job records input hashes, settings and R versions.
