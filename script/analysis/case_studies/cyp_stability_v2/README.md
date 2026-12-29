# CYP4F11 and TSKS extended refits

From /project2/mstephens/wdenault/susie_mix run the following after uploading cyp_stability_v2.zip.

```bash
unzip -n cyp_stability_v2.zip && sha256sum --quiet -c cyp_stability_v2/SHA256SUMS && sbatch cyp_stability_v2/run.sh
```

The single job checks both archived runs before extending the cold fits to 1,000 iterations. Copy back only summary/analysis/cyp_stability_v2_JOBID/review.zip. The package includes the required aggregate references and reads the original frozen inputs on RCC.

## Submission and monitoring

The launcher requests 16 hours, 24 GiB and one CPU on caslake using pi-dfreedman. The time is a limit. The R and PLINK locations follow the frozen scan in this project. The script uses the existing R libraries or the bundled standalone SuSiE 0.14.2 fallback. The first job can set up the private fallback inside this release directory. A new submission creates a new result folder named with its job ID. The earlier cyp_stability_v1 and original scans remain unchanged.

Set JOB to the number from sbatch, then run the following in the project root.

```bash
squeue -j "$JOB"
sacct -X -j "$JOB" -o JobID,JobName,State,ExitCode,Elapsed
tail -n 25 "cyp_stability_v2/run_${JOB}.log"
ls -lh "summary/analysis/cyp_stability_v2_${JOB}/review.zip"
```

The log identifies each model before the fit and prints warnings as they occur. A completed job should have exit code 0:0 and a review.zip. If it fails, keep the log. The package checks frozen input fingerprints, donor and marker order, genotype counts and the original unconstrained fits. It verifies the 46 archived Slider results and three matched standalone analyses before starting longer fits.

## Study design

| Target | Donors | Markers | Slider fits per prior and budget | Reference |
|---|---:|---:|---:|---|
| CYP4F11 thyroid | 390 | 3,634 | 9 | 66213724 |
| CYP4F11 adrenal gland | 141 | 3,634 | 7 | 66213724 |
| TSKS skin | 522 | 1,749 | 7 | 66197922 |

The NPMLE and unimodal priors each use the original tissue prior and seed. Slider starts cold under max_iter 100 and 1,000 with tolerance 0.0001, unchanged eligibility and no deleted predictors. Each constraint specifies which SNPs must have delta zero in every component.

* **full** retains the original eligibility rules. **primary_fixed** fixes only P. **primary_only** permits flexibility only at P. **all_fixed** fixes every SNP within Slider.
* **secondary_fixed** fixes the full reference secondary CS. **secondary_only** allows flexibility only in that set. **primary_ld_fixed** fixes P and dosage proxies at r² ≥ 0.80. In thyroid **other_fixed** and **other_only** use the original L1 region.
* **CYP4F11** uses P = rs12985091 and S = rs60938236. The reference secondary CS includes rs56028435. The model can lose P while keeping S, so inspect S membership and the two tracked primary replacements at 15,935,840 and 15,958,833.
* **TSKS** uses P = chr19:49,762,292 T>G and S = chr19:49,761,973 C>T on GRCh38. Both are singleton CSs in the reference runs. P has no other SNP at the LD threshold. The LD control therefore repeats primary_fixed and must agree. It supplies no additional evidence. There is no partner tag, so a separate S set has status “index SNP only”.
* **Standalone SuSiE** is fitted once per tissue per control, independent of the two priors. The workhorse at tolerance 0.001 and 100 iterations must reproduce 66197922. The matched control changes the tolerance to 0.0001. The extended control raises the limit to 1,000. The final no_null_check control additionally sets check_null_threshold to negative infinity. The last comparison tests sensitivity to the standalone EM null-variance check. Other implementation differences can remain.

## Reading the results

Start with paired.csv for the 46 comparisons of the same constraints across iteration limits. Inspect the convergence flags and final iteration counts. Use fits.csv for all 104 fits including the 12 standalone results. Check exact memberships and ties in components.csv, marker-specific PIPs and delta estimates in tags.csv, and thresholds and rejected sets in filters.csv and unfiltered.csv. The filter retains nominal 95% sets with minimum absolute correlation above 0.5. A diffuse rejected set can include both markers without resolving them. Component log Bayes factors measure association conditional on the other fitted effects.

At TSKS the main question is whether the primary singleton remains and fixing P removes the distinct S CS under both priors, while primary_only and secondary_fixed retain it. In adrenal gland check whether all_fixed still retains S at the larger limit. At thyroid check the replacement lead and whether S persists after fixing the linked region. Retention at the iteration cap still warrants a convergence caveat.

## Local checks

Build from the susie_mix root with `python -B script/analysis/case_studies/cyp_stability_v2/build.py NEW_FOLDER/cyp_stability_v2.zip`. The builder reads the original v1 release and the two archived jobs. For synthetic tests in a fresh extracted parent, set REFIT_SCAN to the absolute path of slider_fit_npmle_unimod/runtime/scan. Use the original package libraries. Run `Rscript --vanilla cyp_stability_v2/test.R` followed by `python3 cyp_stability_v2/pack.py cyp_stability_v2_1234`. The synthetic test uses a shorter 110-iteration Slider extension and exercises the 1,000-iteration standalone settings. No GTEx donor data are in the bundle.
