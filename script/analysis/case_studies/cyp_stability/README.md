# Optional CYP4F11 stability check

Upload cyp_stability_v1.zip to the RCC susie_mix project. From that directory run

```sh
unzip -n cyp_stability_v1.zip
sha256sum --quiet -c cyp_stability_v1/SHA256SUMS && sbatch cyp_stability_v1/run.sh
```

Sync only the printed `summary/analysis/cyp_stability_v1_JOBID/review.zip`. The job uses the frozen data and requires the same input checksums as job 66213724. No prior result directory is needed. It writes a new folder per job. Only aggregate diagnostics are exported.

## Read fits.csv first

Both tissues and priors repeat all 32 Slider fits at the original 100-iteration limit, tolerance 0.0001. The unrestricted replay also checks the original scan. The other replays must match the job's CS members and leads, tag PIPs, selected component summaries, ELBO, ELL and iteration status before any longer fits begin. Next the same masks run from cold starts at 1,000 iterations with the tolerance unchanged. Reaching the limit does not exclude a fit.

* Compare full with primary_fixed. Only rs12985091 is forced additive. Compare the secondary lead, PIP, CS size, tag probability and component log Bayes factor for rs60938236. The latter measures conditional association. Track the partner rs56028435 separately.
* In tags.csv, primary, proxy1 and proxy2 are chromosome 19 positions 15,934,939, 15,935,840 and 15,958,833. Use primary_r2, PIP and the high-purity membership fields to distinguish primary replacement from secondary loss. In components.csv, lead_r2_primary is measured in the actual tissue. Only one or both primary tags may be present in a refit. The primary_ld_fixed mask includes the primary and all dosage proxies at r² of at least 0.8.
* Compare the primary_only and all_fixed models. The first permits a nonzero departure only at the primary. The second forces all SNPs additive within Slider. secondary_fixed constrains the full original secondary set. secondary_only permits flexibility only inside it. The two additional thyroid controls concern L1. The original genotype-count rule applies throughout.
* Four separate SuSiE 0.14.2 fits per tissue use the identical design. The workhorse uses 100 iterations and tolerance 0.001. It must reproduce the tag PIPs, iteration count, ELL, ELBO and retained CS count in job 66197922. The matched and extended fits use tolerance 0.0001 and caps of 100 and 1,000. Compare all_fixed against matched and extended at the corresponding caps. The fourth fit, no_null_check, repeats extended with check_null_threshold set to negative infinity. This disables the standalone EM likelihood check that can set the prior variance to zero. A change in this contrast would show sensitivity to that rule. The Slider implementation also refreshes posterior moments after updating the variance. Comparisons across different implementations cannot isolate one numerical difference.
* All standalone rows use NPMLE target sets for scoring. SuSiE uses minimum purity zero before applying the common reporting cutoff. Use n_cs, checked and dosage for retained results. Track residual variance and the number of active components alongside PIP. Comparisons of ELBO across implementations are descriptive.
* Compare the native, independently recomputed native, raw dosage and before-purity classifications in filters.csv. Large rejected sets can include both tags without isolating a secondary signal. In unfiltered.csv the raw minimum for a large failing set can be an upper bound. Record how many eligible signals remain after checking the original component identities. Do not use the absence of rs12985091 alone to declare loss of the secondary signal.

To regenerate the package from susie_mix, use `python -B script/analysis/case_studies/cyp_stability/build.py FRESH_PATH.zip`. The builder loads the verified cyp27_v1 package, reuses its frozen-input loader and annotates its evaluator for standalone additive fits. From a clean extraction, set REFIT_SCAN to the scan directory and run `Rscript --vanilla cyp_stability_v1/test.R` followed by `python3 cyp_stability_v1/pack.py cyp_stability_v1_1234`. These tests use simulated data.
