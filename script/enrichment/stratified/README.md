# Iteration 18 MIX colocalization and stratified Slider enrichment

Run from the RCC susie_mix root. This release uses the four-model GTEx comparison from `rcc_update_segdup.zip`, the two verified historical follow-up archives, and the full fixed-prior summaries. It writes a separate timestamped run. Leave the original scripts, 298 summary chunks and GWAS inputs in place. No simulations, EM rounds, fine-mapping reruns or new GWAS downloads are needed.

## Launch

Upload `mix18_followup.zip` to the project root, then run

```bash
cd /project2/mstephens/wdenault/susie_mix
unzip -n mix18_followup.zip
bash mix18_followup/run.sh preflight
```

Preflight checks the installed sources, annotation inputs, archived GWAS manifest and CS delta summaries without submitting work. The default parent key is `775a3f3063e2bd32a134ce74390bf8ff`. Use the exact key printed by the parent if a new verified comparison was run, by setting MIX18_KEY in your environment for every command.

The parent must finish the full enrichment stage. A pilot does not create those tables. If only pilots have run, check their logs. To run both main studies once after pilot success, use `bash rcc_segdup/studies.sh full`. If only the parent enrichment is needed, use `bash enrich_segdup/run.sh full` instead. Skip both commands if already submitted.

Once the parent report succeeds, run

```bash
bash mix18_followup/run.sh start
bash mix18_followup/run.sh status
```

Alternatively, to queue the follow-up while the full report is still pending or running, use the following in place of start. Verify that exactly one mx18report is listed for this project. The report must succeed for any follow-up job to run.

```bash
squeue -u "$USER" -n mx18report -o "%.18i %.16j %.12T %Z"
read -rp 'Full mx18report job number? ' report_id
bash mix18_followup/run.sh start "$report_id"
```

The preparation job checks hashes, the actual chunk contents and the common set of gene–tissue pairs. The CS and recurrence jobs can proceed independently of colocalization. The five-gene MIX pilot must produce an assessable high-purity H4 before a 32-task array starts, with up to five tasks running concurrently. Resource requests are limits. The pilot logs and Slurm accounting give actual timings.

## Finding results

```bash
base=enrichment/comparison/mix18_followup/${MIX18_KEY:-775a3f3063e2bd32a134ce74390bf8ff}
id=$(cat "$base/latest.txt")
out=$base/$id
cat "$out/jobs.tsv"
ls "$out/logs/"
cat "$out/tables/audit/pilot.csv"
ls -lh "$out/review.zip"
```

Sync the final `review.zip`. It includes only analysis tables, provenance, this guide and checksums. It omits raw phenotypes, genotypes, job logs and fit caches. For a failure, inspect the named task log. Once the queue is empty for this run, `bash mix18_followup/run.sh resume "$id"` reuses completed CS and recurrence folders and atomic worker checkpoints within a prepared run. If preparation itself failed or the code changed, correct the issue and start a fresh run. No prior run directory is overwritten.

## Interpreting enrichment

The population is the parent study's common support for additive SuSiE, SNP-collapsed MIX iteration 18, NPMLE Slider and unimodal Slider. High purity means minimum absolute LD correlation greater than 0.50. Compare the two Slider priors separately. Their underlying observations overlap.

* Start with `tables/cs/cs_contrasts.csv`. Select NPMLE, slider_vs_local, the all subset, full score, cutoff 0.05, group low versus other. Compare all and no_segdup. Then compare positive versus negative, and repeat with unimodal. Estimates are differences in percentage points with 95% intervals clustered by 1-Mb TSS block. The interval for a group contrast accounts for blocks shared between groups. These are exploratory intervals across overlapping comparisons.
* `cs_estimates.csv`, `cs_membership.csv` and `cs_by_tissue.csv` give the underlying results. Cutoffs are strict CS delta lfsr below 0.01, 0.05 or 0.10. Low or called means below the cutoff. Other includes equality. Direction is the larger of the positive and negative posterior probabilities under the stored allele coding. Reversing the allele reverses the sign. It does not identify which allele increases expression. Separate bins cover lfsr and absolute posterior mean delta. The other_23_tissues sensitivity omits Ovary, Prostate, Uterus and Vagina.
* The full score uses component alpha over all tested SNPs. The lead score excludes ties. Compare with the local tested window, the matched high-purity additive set, and the available matched low-purity additive precursor. The latter is rechecked against the original additive fits. Classes are shared, new, additional and other_unmatched. New requires no high-purity additive set in that region and no overlap with any reported additive set. Additional includes remaining unmatched Slider sets where Slider reports more high-purity sets. Low-purity overlap is also shown as a separate, potentially overlapping subgroup.
* `slider_mix_pairs.csv` and `slider_minus_mix.csv` directly match each Slider prior to collapsed MIX. Positive-overlap matches maximize pair count and then total Jaccard within each gene and tissue. Coding shares describe posterior mass in the retained CS. MIX has no calibrated Slider delta lfsr. Low, positive and negative strata always refer to Slider. The parent report supplies the overall PIP bins, CS counts and purity comparisons.
* Pooled DNase clusters and phastCons 100-way conserved elements are evaluated with and without segmental duplications. The unmasked results also measure duplication overlap itself. The primary mask removes an entire CS containing any duplicated SNP and requires both sets clean for paired comparisons. Matches stay fixed. Scores are renormalized over all clean tested SNPs and compared with the clean background.
* `mpra_by_cs.csv` reports Blood and Liver MPRA hit fractions for assayed members or untied leads by class, sign, threshold and mask. Unassayed variants are unknown. A CS contributes one score among measured sets.
* `tables/recurrence/member_enrichment.csv` uses SNP delta lfsr. The same gene and counted-allele SNP must be estimable in at least two eligible tissues and pass the threshold in at least two for recurrence. The reference group passes in zero or one. Compare positive, negative, concordant and mixed signs. Inspect member, untied lead, PIP at least 0.50 or 0.90 and lead with PIP at least 0.50 analyses. Both SNP-only and whole-CS masks apply before counting tissues. Pair weighting and equal gene weighting show sensitivity to large sets. Shared donors and LD limit independence. See member_counts, member_candidates, member_qc, member_mpra and member_README.

* A separate screen in `tables/recurrence/cs_lead_stats.csv` uses **CS lfsr** and requires the same gene and untied lead SNP in at least two tissues. The SNP itself is scored for annotations. Each qualifying tissue must pass the minimum lead PIP, with cutoffs of 0, 0.50 and 0.90. Multiple CSs led by the same SNP in one gene and tissue are excluded as ambiguous. The clean analysis drops the entire affected CS. See also cs_lead_candidates and cs_lead_mpra. For both recurrence screens the assay tables place a measured SNP with conflicting recurrent signs across genes in the mixed group.

## Interpreting colocalization

The analysis reuses archived SuSiE-RSS components for Alzheimer’s disease, Crohn’s disease and platelet count. See `tables/audit/gwas_coverage.csv` and `coloc_eligibility.csv` for the scope. Counts are CS by GWAS component comparisons and can include repeated genes, loci and tissues. The matched four-way comparison is conditional on the same additive anchor and GWAS signal. Separate two-model results include MIX-only signals.

1. MIX alpha is summed across retained codings within each SNP and component before constructing 95% sets. Cached component, size, mass, lead and PIP are checked against the saved fit. The SNP BF is a within-SNP prior-weighted average of coding-specific BFs on the linear scale. Coding weights, fitted alpha and saved normalizers are checked. Missing or inconsistent evidence is recorded in `tables/coloc/bf_audit.csv`. Unassessed comparisons have missing H4.
2. The verified coloc settings use p1 and p2 of 0.0001, p12 of 0.00001, at least 100 shared SNPs and at least 90% retained GWAS and eQTL mass. H4 of at least 0.8 denotes support. Inspect `coloc_pairs.csv`, `coloc_changes.csv`, `four_model_summary.csv` and `four_model_switches.csv`. The last two require common matched signals. Top-SNP switch denominators exclude ties.
3. `no_segdup_coloc_pairs.csv` and `no_segdup_coloc_changes.csv` recalculate additive and MIX coloc using only shared positions outside duplications, with original component assignments and full mass denominators. `four_model_delta_and_mask.csv` links matched high-purity results with both Slider lfsrs, posterior means and clean-SNP H4s. `four_model_mask_summary.csv` distinguishes the original sample, restriction to four clean CSs and recomputation on clean SNPs using the same four clean CSs. If masking leaves too little evidence the component is unassessed. H4 gains and losses use only comparisons still assessable for all four. No model is refitted after masking. These filters cannot remove mapping artifacts already present in expression data.

## Local sources

Rebuild with `python script/enrichment/stratified/build.py`. The companion R sources live under `script/analysis/colocalization/mix18` and the launcher under `job/enrichment/mix18_followup.sh`. Run the adjacent tests from the local project root. The deployed SHA256SUMS checks both the packaged code and the pinned RCC source dependencies.
