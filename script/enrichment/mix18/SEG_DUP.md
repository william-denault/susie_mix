# Four-method GTEx enrichment with segmental duplication exclusions

Run this release from the existing RCC project. It reads the completed scans, reuses the verified GRCh38 annotation cache and reconstructs MIX dosage LD with PLINK 2. It does not refit or change the source data. The earlier enrichment release counted overlaps with duplications. This release computes intersections with the other annotations and removes those positions from both numerator and background.

## Launch

Use one ZIP. The standalone release is `enrich_segdup.zip`. The combined `rcc_update_segdup.zip` also contains the paired simulation and project navigation tools. Either one provides the same enrichment directory.

```bash
cd /project2/mstephens/wdenault/susie_mix
unzip -n rcc_update_segdup.zip
bash enrich_segdup/run.sh start
```

This checks the release, manifests, files, and track caches. The pilot runs on a compute node. The worker array depends on a successful pilot, and the report depends on all workers succeeding. No simulation or layout changes are triggered by this command. For manual staging, run `preflight`, `pilot` and then `full` separately in place of `start`. Do not submit the same jobs twice.

```bash
squeue -u "$USER"
tail -n 15 enrichment/comparison/mix18_segdup/logs/mx18pilot_*.log
tail -n 15 enrichment/comparison/mix18_segdup/logs/mx18report_*.log
```

The defaults are 64 array tasks, at most four concurrent, 64 GiB and two cores per task, 23 hours per worker. Adjust `MIX_WORKERS`, `MIX_PARALLEL`, `MIX_ACCOUNT` or `GTEX_DATA_DIR` before submission if needed. Expect substantial I/O. All four fitted scans are read for matched genes because the previous locus counts did not retain intersections of annotations. The pilot must find a gene with a retained MIX set, at least one unmasked CS, and at least one excluded tested SNP. It exercises both summaries. After failed workers have stopped, running `bash enrich_segdup/run.sh full` again reuses successful chunks and resubmits the report. Keep source scans, code and tracks immutable throughout the run.

Return **`enrichment/comparison/mix18_segdup/<key>/review.zip`**. Keep the checkpoint directory and full MIX summaries under `summary/susie_mix/iteration_018_snp/<key>/` on RCC. No donor-level files are included in the report.

## Definitions

- **Paired sample.** The starting cohort consists of 398,256 matched gene–tissue pairs in verified run `8f79c76c10da0bff72ac3bb867abdb24`, including pairs with no CS. The four-model results use its intersection with eligible round 018 MIX pairs. All four use the same SNP identities after GRCh38 allele-aware matching. Donor counts must match. The two Slider donor lists must agree. The original additive and MIX records do not permit an independent identity check for every donor.
- **MIX.** Sum additive, recessive and dominant alpha for each SNP within each effect. Use the collapsed alpha both for PIPs across active effects and for the smallest 95% CS. Deduplicate identical sets. Different effects may still share members. The MIX filter uses the minimum absolute dosage correlation over all SNP pairs. The main comparison retains the original saved additive and Slider sets and their native purities. The separate MIX overlap tables reconstruct additive sets using the same dosage calculation as MIX.
- **Exclusions.** Each GRCh38 SNP position is checked against the UCSC genomicSuperDups BED intervals using the zero-based position POS minus one. The primary rule drops a whole high-purity CS if any member overlaps. It leaves retained sets and purities unchanged. The rule does not test the span between SNP positions. PIP summaries exclude individual overlapping SNPs across the entire tested window, including those outside any CS. Remaining PIPs stay unchanged. These are sensitivity analyses of reported results. Associations mediated by LD with excluded variants may persist.
- **Validation.** The program checks original PIP bins for additive and both Slider priors by annotation on complete TSS blocks against all 772 archived blocks. It also compares the unfiltered component scores, sizes and backgrounds for matched CSs against the original archive. The program stops on mismatches. Fresh per-pair PIPs allow matched pairs in partially observed blocks to contribute to both runs.

## What to read

1. `support.csv`, `omissions.csv` and `mask_by_tissue.csv` give denominators. In `cs_counts.csv`, compare `original` and `any_member` at cutoff 0.50. All cutoffs are strict. The relative gain is the net CS difference divided by the corresponding retained additive count. The fraction of net excess retained uses the original difference as denominator when positive. This does not track individual discoveries. The same table includes lead-only exclusion, dropping whole pairs with a hit in any of the four methods, and removing every pair with any tested SNP in a duplication. See `cs_counts_by_tissue.csv` and `cs_mask.csv` for details.
2. Compare `all/` and `no_segdup/` on the same paired support. The two enrichment targets are phastCons 100-way elements and pooled DNase clusters. Segmental duplication itself is only a control in the unmasked report. `pip_four_models.csv` includes all tested SNP–gene–tissue occurrences. `pip_ge_090.csv` compares the fraction of annotated occurrences at PIP ≥0.90 with the corresponding background across all bins. Paired differences in enrichment use the same 1-Mb TSS blocks and pointwise 95% normal intervals.
3. In `cs_four_models.csv` each retained CS contributes once. The unfiltered score uses all SNPs in the single-effect posterior. In `no_segdup/`, the component score divides the annotated mass on remaining SNPs by their total mass, even when the only excluded SNPs were outside the CS. The background is the local mean among remaining tested SNPs. Tied leads are omitted from lead scores. `cs_shared_regions.csv` first averages across sets within each region, then compares regions with at least one set for every model. This does not establish one-to-one matching of causal signals.
4. `mpra_*.csv` separately covers K562 in Blood and HepG2 in Liver. Tier 1 and tier 1+2 are nested. Unassayed SNPs are missing. Count each assayed SNP once per tissue, using the maximum PIP across matched genes. In `mpra_cs.csv` use `member_clean_cs` and `lead_clean_cs` for the whole-set exclusion. The rows labelled simply `member` and `lead` in the masked report exclude only duplicate positions. Check denominators before interpreting these sparse subsets.

Counts measure reported signals. Neither a higher count nor stronger annotation enrichment establishes higher fine-mapping power. These backgrounds do not match MAF, LD or distance to the transcription start site.

## Reproduction and checks

From the local project, run `python3 script/enrichment/mix18/build.py --segdup` and then `python3 script/maintenance/build_update.py --segdup`. Run the R scripts `test_archive.R`, `test_segdup.R`, `test_mpra.R` and `test_slider_reader.R` with Rscript from the project root. The corresponding local three-method sensitivity checks are `local_cs_audit.R`, `local_gain.R` and `local_window.R` in `script/enrichment/mix18/`. They require the existing agreement tables and verified run. The four-method results require the original RCC fits.
