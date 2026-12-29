# GTEx case evidence from saved fits

Run on RCC from the original susie_mix root after unpacking the case bundle.
The job reads the existing gene fits, with no model fits or PLINK calls.

```bash
cd /project2/mstephens/wdenault/susie_mix
sbatch case_lbf/run.sh
```

For job 12345 the log is `case_lbf/lbf_12345.log`. After `COMPLETED` and
exit 0, sync `summary/analysis/case_lbf_12345/` including its `COMPLETE`
marker. Each submission uses a fresh identifier. Keep the original fits on
RCC. No individual expression, genotypes or donor identifiers are exported.

* `targets.csv` contains one row per gene and tissue. The `file` column gives
  the shared indexed Slider filename (`gene_NNNNNN.rds`). Gene, method,
  index and completion are verified against each checkpoint.
* `sets.csv` includes **all reported sets**, including low-purity sets.
  The key is gene, tissue, model (additive, npmle, unimodal), cs.
  The additive baseline is recorded once. `high_purity` means minimum
  absolute correlation > 0.5. The saved CS index maps each set to its
  component, even when set order differs from component order.
  `component_lbf` is the saved component log BF and `lead_lbf` is the
  conditional SNP log BF at the maximum-alpha member of the set.
  These are natural logs of evidence for a single effect given the other
  fitted components. Neither measures evidence for non-additivity by
  itself. Slider averages over its fitted tissue prior on delta.
  Values missing from the original objects stay empty. Check `lbf_status`
  before analysis. With SNP prior weights available the job checks the
  log normalizer and all posterior weights, allowing the historical
  additive implementation's machine-epsilon adjustment.
* `regions.csv` compares each Slider prior against the same SuSiE 1.0
  baseline. The key is gene, tissue, method. It includes zero-CS fits and
  unavailable comparisons. For each fit, expected log likelihood is the
  final ELBO plus the sum of saved KL terms. `likelihood_difference` is
  **twice** the Slider minus additive difference, a descriptive region
  score. It has no calibrated likelihood-ratio test p-value. Compare
  `n_snps_additive`, `n_snps_slider` and `n_common_snps` for predictor
  agreement. `sample_check=counts_match_ids_unavailable` means donor
  counts agree and the original comparison lacked full sample IDs.

The source objects are `results/GENE.rds` and
`slider_fit_npmle_unimod/current/METHOD/iteration_001/results/FILE`.
The exporter rechecks `agreement_summary.csv` and `agreement_cs.csv` in
`slider_fit_npmle_unimod/summaries/METHOD/vs_susie1.0/` for set counts,
lead positions, IDs, marginal PIPs, purities and expected log likelihood
differences. An inconsistent export stops before publishing the marker.

The original source is `script/analysis/case_studies/lbf/export.R` and
the launcher is `job/analysis/case_lbf.sh`. To test offline from a checkout,
run `Rscript --vanilla script/analysis/case_studies/lbf/test_export.R`.
