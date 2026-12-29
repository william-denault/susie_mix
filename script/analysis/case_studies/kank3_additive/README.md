# KANK3 in testis

This is a single paired sensitivity analysis. It preserves the historic GTEx scan.

From the original RCC project root, upload the ZIP and run

```bash
cd /project2/mstephens/wdenault/susie_mix
unzip -n kank3_additive.zip
sha256sum --quiet -c kank3_additive/SHA256SUMS && sbatch kank3_additive/run.sh
```

Use the job number printed by sbatch in place of 12345.

```bash
id=12345
sacct -X -j "$id" --format=JobID,State,ExitCode,Elapsed
tail -30 "kank3_additive/run_${id}.log"
ls -lh "summary/analysis/kank3_additive_${id}/review.zip"
```

The job requests one CPU and 24 GiB for up to 45 minutes, mostly for the frozen PLINK extraction. One additive fit runs. Both Slider fits are reused. To inspect the original failure without waiting, read the log or original_status.txt. Sync only review.zip after completion. Extract it in the local summary/analysis directory. The output folder includes the job number. Keep the original RCC fit, the refit RDS and any raw diagnostic on RCC.

## Why a separate refit

Chunk 122 in the four-method audit records an additive gene error. The agreement tables lack a KANK3 tissue record, including testis. The historical 27-SNP additive set remains unpaired. The script reads results/KANK3.rds for its original exception before attempting the fit. It never writes there.

The job reads the fixed-prior manifest, cached expression/covariates and archived GTEx genotypes through the original scan helpers. It checks the cache and helper fingerprints, donor and SNP IDs in order, genotype class counts, minor allele orientation, expression read summaries and minimum marginal p-value against both Slider checkpoints. It requires 211 donors and 2,491 SNPs and reconciles all four Slider components with the RCC job 66173564 extract. Its dependency resolver uses the existing RCC library setup from the simulation jobs. The release includes the project's offline susieR 0.14.2 source fallback.

Additive settings follow the September workhorse at 664a9b1f7 with susieR 0.14.2, L=10, standardize=FALSE, EM, 95% sets, min_abs_corr=0, max_iter=100, tol=0.001 and n_purity=100. A strict purity >0.50 is recorded separately. Seed 1 and the original permutation draw precede the fit. This reproduces the working settings on the matched Slider inputs and does not change the historical scan denominator.

## Review files

* sets.csv and regions.csv follow the previous LBF export columns. matched_refit distinguishes this analysis from a historic fit. The difference is twice the Slider minus additive expected log likelihood, using the final ELBO plus the sum of KL terms within each fit. This is a descriptive fit comparison without a calibrated p-value.
* Component LBF is the log Bayes factor for a single effect averaged over the full predictor prior before taking the log. Lead LBF is specific to the maximum-alpha CS member. Neither measures evidence for non-additivity.
* components.csv includes exact CS membership, ties, distance to the nearest reported SuSiE lead at any purity, and Slider CS and lead delta estimates and lfsrs. Recompute the nearest distance from the lead positions for a high-purity-only comparison. Overlaps are listed separately by purity. pips.csv gives all three regional PIP profiles and Slider SNP sign calls using a 0.05 threshold. No per-donor observations are in the archive.
* inputs.csv, provenance.txt and COMPLETE record source fingerprints, software and completion. Job IDs identify separate reruns.

To rebuild locally, run python -B script/analysis/case_studies/kank3_additive/build.py from the project root with a fresh destination. To test a release, unpack it in a temporary directory and run Rscript --vanilla kank3_additive/test.R from that directory with susieR 0.14.2, susieRSlidePrior 0.3.0 and data.table on the R library path.
