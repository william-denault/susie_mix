# Completed RCC bundle — 2026-12-02

LATEST: v2 fixes the real RCC failure `Ambiguous L1 gene identity map`.
Delivered artifact: `output/slider_frozen_refit_001_rcc_2026-12-02_v2.zip`
(34,222 bytes; SHA256
`25c1545cfeb58a5d589ef2741403147a1c0e46f932162c0a9a865b3823a94f64`).

RCC history: initial job 64378817 failed because ggplot2 could not load. User
installed mixsqp/ggplot2 into `$HOME/R/frozen_slider_001_R42`; both loaded.
Job 64379098 then failed BEFORE manifest creation at fr_pvalues's global
ambiguity check, in `run_20261202_124308_CWE7Yr`. No likelihood extraction
was attempted. This is not evidence of missing likelihood fields.

v2 keeps exact gene/tissue matches, deduplicates identical fallback mappings,
marks many-to-many fallback IDs as missing p values only where fallback is
needed, preserves PAR_Y and non-version suffixes, and writes
gene_identity_audit.csv. Added check_inputs.R: read-only metadata validation
and saved-likelihood reconstruction in a small sample before resubmission.
No numerical fitting settings or input data were changed.

Validation PASSED: new tests/test_identity_map.R, integration test with
ambiguous/duplicate fixtures and preflight, full tests after ZIP extraction,
ZIP CRCs, SHA256 manifest, LF encoding, shell executable flags. Evidence:
`tmp/frozen_001_identity_validation_v2.log`,
`tmp/frozen_001_pipeline_validation_v2.log`,
`tmp/frozen_001_bundle_5cp1tsuz/validation_v2.log`,
`tmp/frozen_001_bundle_validation_v2.json`.

User should upload/unzip v2 into project root, export
SUSIE_ANALYSIS_R_LIBRARY and R_LIBS_USER as above, run check_inputs.R, and
submit a NEW run if the preflight passes. Existing packages need no reinstall.
We have not accessed RCC or submitted the replacement job ourselves.

## Original v1 delivery (historical)

The user resumed and the bundle is now complete:
`output/slider_frozen_refit_001_rcc_2026-12-02.zip` (30,037 bytes).
SHA256: `c9334ccc0b628aedc98a7f9e3675739872c2ffeddf9da57b5262a7fdb3e1208d`.

Portable integration test PASSED from the extracted ZIP, as did the RStudio
entry-point/default-settings check. Packaged job scripts passed Bash syntax
checks. The local mock launcher test passed account/resource, resume,
output-path, environment and concurrent-writer checks. ZIP CRCs, LF encoding,
job executable flags and all per-file SHA256 entries were verified. A fixture
comparison PNG was visually inspected. README.txt and VALIDATION.txt are
included in the ZIP. No RCC job was submitted and no original result changed.

Evidence logs:
- `tmp/frozen_001_pipeline_validation.log`
- `tmp/frozen_001_shell_validation.log`
- `tmp/frozen_001_bundle_c31h3h13/validation.log`
- `tmp/frozen_001_bundle_validation.json`

The historical pause notes below describe the implementation and are retained
for context. Their remaining-work checklist has now been completed.

## Historical pause checkpoint

Resume instruction: **Resume the RCC frozen iteration-001 bundle; read this handoff first.**

The implementation is saved locally. The deliverable ZIP has not yet been built. No RCC job has been submitted and no source iteration-001 results have been changed.

## Authorized task and defaults

Prepare a portable bundle with the correct project-relative script and job folders for RCC. Fit frozen unrestricted NPMLE and asymmetric discrete unimodal-at-zero priors from the informed Slider iteration 001. Use **2 zero pseudocounts in both methods**, all tissues, and four selection cohorts: all genes, minimum additive p < 1e-2, p < 1e-4, p < 1e-6. Generate plots for every combination and likelihood comparisons. Use Slurm account **pi-dfreedman** (verified in existing project jobs), caslake partition/qos. No bootstraps, no minibatch EM, no new gene refits, no variance updates.

Latest clarification was interpreted as the already agreed thresholds 1e-2, 1e-4, 1e-6. Keep genes below each threshold. Plot values below 1e-3 as dots at zero; larger values as triangles; this changes display only.

## Saved implementation

- `script/analysis_slider_em/frozen_refit_001/settings.R`: user-editable defaults.
- `script/analysis_slider_em/frozen_refit_001/run.R`: RCC CLI / RStudio entry point.
- `script/analysis_slider_em/frozen_refit_001/pipeline.R`: extraction, checkpointing, fitting, cross-evaluation, plots.
- `script/analysis_slider_em/frozen_refit_001/support/slider_em_utils.R`: local utility snapshot.
- `script/analysis_slider_em/frozen_refit_001/support/frozen_prior_refit_functions.R`: fitting/extraction helper snapshot.
- `script/analysis_slider_em/frozen_refit_001/tests/test_pipeline.R`: fixture integration test.
- `job/refit_frozen_slider_001`: one CPU, 40 GB, 23 hours, R/4.2.0, flock.
- `job/submit_frozen_slider_001.sh`: new output or resume; explicit Slurm account/resources.

Also modified existing `script/analysis_slider_em/frozen_prior_refit_functions.R`: tighter mixsqp tolerances and warm retry when needed to satisfy KKT < 1e-6. This change is included in the dedicated support snapshot. Keep snapshots synchronized if further changes are needed.

## Paths and provenance

Project default: `/project2/mstephens/wdenault/susie_mix`.

Saved fit source: `results_slide_prior_smooth_em_2026-11-19/iteration_001/results/gene_NNNNNN.rds`; manifest at `results_slide_prior_smooth_em_2026-11-19/inputs/genes.csv`.

P-value metadata only: `experiments/slider_l1_initialization/run_susie_2026-11-19/reports/full/summary/gene_summary.csv`. L1 likelihoods and variances are NOT used for the frozen fits. Prefer saved neg_log10_min_p_additive and compare directly against -log10(cutoff) to preserve strict equality boundaries. Missing p values remain in the unfiltered cohort only. Join gene+tissue first, expression_id fallback if available; audit joins and mismatches.

Outputs go to a new directory under `summary_slider_em/frozen_refit_001/run_*`. The submit script prints the directory and exact resume command. R can resume via the same output directory and settings. Manifest freezes source snapshot, configuration, code hashes, metadata hashes and package versions. Gene extraction is checkpointed after every gene, prior fits after each tissue/filter/method. No source prior is overwritten.

Main outputs: `refitted_priors.csv`, `likelihood_scores.csv` (cross-evaluation), `likelihood_scores_all_genes.csv`, `overall_likelihood_scores.csv`, `cohorts.csv`, audits, compact likelihood RDS files, `refit.rds`, PNG plots for every cohort and method plus score plots, `COMPLETE.txt`.

## Essential scientific qualification

For each active saved gene/effect row, recover relative component likelihoods as

`A[j] = q_fixed + delta_prior_counts[effect,j] / actual_saved_delta_prior[j]`.

q_fixed is forced-additive/null SNP posterior mass. Require strictly positive original prior, validate normalization against that prior, exclude V=0 effects (constant contribution). These are likelihoods at each component's **last saved coordinate update**, not necessarily freshly computed final residual likelihoods. They are not the full multi-effect marginal likelihood.

Optimize `sum_selected_rows log(A %*% pi) + 2*log(pi[zero])`, with the penalty once per tissue fit. NPMLE is unrestricted simplex; unimodal model uses mixtures of 81 discrete uniforms on contiguous grid intervals containing zero, enforcing nondecreasing weights up to zero and nonincreasing weights thereafter, with asymmetry and tied modes allowed.

Evaluate EVERY candidate on the SAME unfiltered extracted rows within tissue and also on every filtered cohort. Save unpenalized log scores and penalized scores separately. Scores are relative to the saved source evidence, whose original-prior data score is zero per row. They are conditional surrogate scores, not absolute full marginal likelihoods. Sum across tissues only with matching coverage (`comparable_all_tissues`). All-gene NPMLE wins its own penalized training objective by construction; training scores do not establish predictive or true-prior superiority.

Iteration-cap fits are included by default and flagged. QC/no-fit tissues and missing files are audited. New source files appearing after the snapshot are ignored; COMPLETE means snapshot complete, not necessarily that the source run finished all genes.

## Validation state at pause

Existing native test `script/analysis_slider_em/tests/test_frozen_prior_refit.R` PASSED after optimizer tightening. It tested native L1 reconstruction, forced/null offsets, V=0 exclusion, known optima and pseudocounts. Multi-effect comparison showed earlier-coordinate vs final-residual differences, reinforcing the qualification above. Output: `tmp/frozen_refit_test_20261202_115822/output`.

New test found and fixed a strict-threshold rounding bug: keep p values in negative-log10 units. A subsequent test expectation was corrected from counts 12,9,6,4 to **12,8,6,4**.

Latest test fixture: `tmp/frozen_001_fixture_1b0475c3489`. Its `analysis/COMPLETE.txt` exists (12:02:33 local), and `incomplete_test/errors.csv` exists from the final intentional invalid-input case. This indicates the test reached its final rejection check, but its captured console PASS/exit status was lost during context compaction. Confirm the final test result on resume (a single rerun with a saved console log is reasonable). Do not report a recorded PASS until confirmed.

New integration assertions cover both methods, four filters, 2 pseudocounts, strict boundaries, missing p, expression-ID fallback, no-fit tissues, monotonicity, independent likelihood recomputation, identical all-gene evaluation rows, resume with unchanged checkpoint mtimes, source preservation, changed-config/source rejection, and invalid checkpoint failure without final fits.

Process inventory via Get-CimInstance was unavailable in this sandbox at pause. No new fit/test was started during pause preparation. The last test's completed fixture is already on disk. No remote process was launched.

## Remaining work, in order

1. Confirm latest integration test; save output to a validation log. Fix only outstanding failures.
2. Validate shell scripts using bash -n and ideally mock sbatch submission; do not submit an actual RCC job. Bash is not on PATH; check bundled Git's usr/bin/bash.exe. The previous search output was lost. Possible bundled Git root: `C:/Program Files/WindowsApps/OpenAI.CodexPrimaryRuntime.v26-1130-87-0_26.1130.87.0_x64__3k8sg7r9htsxt/dependencies/native/git`.
3. Inspect at least one fixture PNG, verify plot output and score tables. Check package/copy consistency and scoped diff.
4. Write README.txt and VALIDATION.txt in the dedicated script folder: install, run, resume, all defaults, source/output paths, packages and optional SUSIE_ANALYSIS_R_LIBRARY, no source overwrite, snapshot semantics and the scientific score qualification. Only one RStudio writer per output directory.
5. Build `output/slider_frozen_refit_001_rcc_2026-12-02.zip` (or another clearly named unique bundle), preserving project-relative `script/analysis_slider_em/frozen_refit_001/...` and `job/...` paths. Include support scripts, settings, tests, documentation and SHA256 hashes. Normalize LF, preserve shell executable mode where feasible. Do not include mock results or unrelated existing scripts/data.
6. Verify ZIP contents and hashes. Final answer links ZIP, gives RCC commands and output location, confirms local validation and that RCC was not run.

Suggested final RCC commands (after upload):

```bash
cd /project2/mstephens/wdenault/susie_mix
unzip -o ~/slider_frozen_refit_001_rcc_2026-12-02.zip -d .
bash job/submit_frozen_slider_001.sh
```

## Local execution details

Workspace: `C:/Document/Serieux/Travail/Data_analysis_and_papers/susie_mix`.

Rscript: `C:/Program Files/R/R-4.6.1/bin/Rscript.exe`.
R library preamble when needed:
`.libPaths(c("C:/Users/willi/AppData/Local/R/win-library/4.6", "C:/Users/willi/AppData/Local/R/win-library/4.5", .libPaths()))`.

Bundled Python: `C:/Program Files/WindowsApps/OpenAI.CodexPrimaryRuntime.v26-1130-87-0_26.1130.87.0_x64__3k8sg7r9htsxt/dependencies/python/python.exe`.

No subagents, no active goal, no remote job. Do not restart earlier simulation experiments; they were previous completed work and are separate from this bundle.
