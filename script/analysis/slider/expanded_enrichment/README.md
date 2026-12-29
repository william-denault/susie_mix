# Expanded GTEx functional enrichment on Midway3

The primary contrast is fixed-prior SuSiE Slider NPMLE minus additive SuSiE 1.0. The default runs NPMLE across the complete saved GTEx scan. Use a fresh run with `EXP_METHODS=both` for the additional unimodal sensitivity. This workflow is independent of GWAS downloads, GWAS fine-mapping and coloc. It never fits or changes an expression model.

## Run

Extract this ZIP with `unzip -n` at the existing `susie_mix` root. Then run

```bash
cd /project2/mstephens/wdenault/susie_mix
bash job/enrichment/slider_expanded_enrichment.sh check
bash job/enrichment/slider_expanded_enrichment.sh submit
bash job/enrichment/slider_expanded_enrichment.sh status
```

Submit once. Status is a one-time query. The launcher uses caslake and `pi-dfreedman` by default. It submits preparation, extraction (96 tasks, at most 10 at a time), two summaries and a final review under Slurm dependencies. Each stage has a 23-hour limit. Use `EXP_WORKERS`, `EXP_PARALLEL` and `SLURM_ACCOUNT` to change scheduling. The workers load python/3.11.9, R/4.2.0 and gsl. R needs data.table. They reuse the existing project R library marker when present. Overrides are `EXP_PYTHON` and `EXP_R_LIBRARY`.

Use the existing `slider_fit_npmle_unimod/current` manifest, completion receipt and per-gene fixed-prior fits, additive files under `results/`, and the old `data/slider_enrichment_coloc/annotations.csv` and referenced UCSC files. A preexisting Wang `mpra_annotations.csv` is included when available. The private engine copy in this release leaves the original runtime and scripts unchanged.

If the initial job fails, inspect `enrichment/comparison/expanded_v1/logs/`. After resolving the problem and waiting for the previous jobs to leave the queue, run

```bash
bash job/enrichment/slider_expanded_enrichment.sh resume
```

Resume reuses the recorded method, panel, bootstrap settings and worker count. It revalidates completed preparation and skips finished blocks. A changed release, changed saved inputs or a different analysis design needs a fresh run ID. For example

```bash
export EXP_RUN=expanded_both_v1 EXP_METHODS=both
bash job/enrichment/slider_expanded_enrichment.sh submit
bash job/enrichment/slider_expanded_enrichment.sh status
```

If compute nodes have restricted HTTPS, use `bash job/enrichment/slider_expanded_enrichment.sh download` from a transfer node sharing the same files before submitting or resuming. This stages only the ENCODE sources. It requires Python 3.9+. Original files are checked against the pinned ENCODE sizes and MD5s and preserved under `data/slider_enrichment_coloc/raw/annotations/encode_ccre_v4`. Downloads total about 814 MB. The ZIP contains the Siraj compressed summary table, UCSC liftOver chain and five eQTL Catalogue files. To run offline without ENCODE, set `EXP_ENCODE=0` with a new ID. Set `EXP_EQTL=0` to omit eQTL Catalogue comparisons.

Transfer **`enrichment/comparison/expanded_v1/review.zip`** when status reports success. Substitute the chosen run ID if changed. Extract into a separate folder and open `index.html`. Run `sha256sum -c REVIEW_SHA256SUMS.txt` there to verify transfer. Detailed signal and pair tables stay on RCC under `enrichment/comparison/<ID>/enrichment/<key>/{all_reported,purity_gt_0.5}/`, with the key directory in `latest_verified.txt`. Staged derived inputs and their coverage audits are under `data/slider_enrichment_coloc/runs/exp_enrichment/<ID>/`. Retain logs, plans and receipts for provenance. Allow extra space for indexed tracks, fit audits, extraction blocks and per-member tables.

## Annotations

- [Siraj et al.](https://www.nature.com/articles/s41586-026-10121-6) and [their processed MPRA data](https://doi.org/10.5281/zenodo.15297965). The input is the original `data/preprocess/mpra_meta.txt.gz` member of `data_preprocess.zip`. GTEx-selected variants enter once, irrespective of membership in other assay arms. The archived `emVar_meta` flag and absolute `log2Skew_meta` are separate outcomes. Of 148,805 input IDs, 134,772 autosomal single nucleotide variants have unique GRCh38 coordinates through the [UCSC hg19 to hg38 chain](https://hgdownload.soe.ucsc.edu/goldenPath/hg19/liftOver/) and pass the measurement checks. Reverse-chain alleles are complemented, then chromosome, coordinate and ordered REF/ALT must match. Nonassayed SNPs remain unknown. Measurements pool cell lines. They support regulatory activity conditional on assay selection. They do not establish heterozygote effects or independent replication of GTEx.
- [ENCODE Registry v4](https://screen.encodeproject.org/index/about). Frozen file accessions, MD5s, biosamples and mappings are in `encode_v4.json`. Among anatomically matched samples, prefer the most input marks and break ties by ascending ENCSR accession. Each is a tissue proxy. Nineteen tissues use complete classification, scoring accessible cCREs overall and promoter-like (PLS), proximal enhancer-like (pELS) and distal enhancer-like (dELS) subsets. The accessible group also includes CA-only, CA-H3K4me3 and CA-CTCF. A nine-position cyclic shift of the alphabetically sorted 19 tissue labels gives a prespecified mismatched accessibility control. Three partial-classification samples (skin, ovary and small intestine) supply accessibility only. Three other proxies (adipose, kidney and PBMC for blood) supply high H3K27ac status only. Each partial family has its own label. Pituitary and salivary gland have no ENCODE assignment. Presence is a SNP position in a positive BED interval. Absent intervals within a declared binary track count as zero. Missing tissues never count as zero. Broad GTEx tissues can combine different anatomical subtypes. The negative control does not adjust for varying peak density.
- [eQTL Catalogue](https://www.ebi.ac.uk/eqtl/Data_access/) release 7. Five non-GTEx gene-expression datasets cover FUSION muscle and adipose tissue, TwinsUK skin, Lepik blood and CommonMind brain. The input manifest is `data/slider_enrichment_coloc/raw/annotations/eqtl_catalogue_r7/sources.csv`. Match unambiguous Ensembl IDs to scan genes and exact GRCh38 SNPs in the same broad tissue. Use the maximum reported PIP per external gene–SNP. Unreported sites remain unknown. Comparisons condition on reported external CS members, so coverage can be very sparse. These are five datasets across four cohorts.
- Starter annotations retain pooled DNase, phastCons 100-way elements and segmental duplications. These address accessibility, sequence conservation and structural context.

## Interpretation and reproducibility

Open `enrichment_report.pdf` in the review archive for paired contrasts, changed leads, CS classes, delta sign and cross-tissue recurrence. The figures show binary scores in percentage points. Each panel has its own scale. Complete numeric results including continuous measurements accompany the PDF. The driver is `script/plot/enrichment/slider_expanded.R` and takes the primary review table directory as its argument.

`recurrent_contrasts.csv` compares the mean annotation of distinct recurrent variants with other variants eligible in multiple tissues. It also breaks out negative, positive and mixed calls. Intervals use 1 Mb blocks defined by SNP position. The CS contrasts use TSS blocks. Neither contrast adjusts for the number of tissues available for a call.

- `purity_gt_0.5/enrichment_contrasts.csv` contains paired full component differences in annotation probability, conditional differences and changed-lead contrasts. Use `paired_shared`, `paired_changed_lead` and `paired_same_lead` as the main comparisons. Every tested SNP contributes to the complete annotation score, including SNPs outside the CS. For partial assays use `delta_score`, requiring each method to assign at least 80% mass to observed sites. The lead analysis uses untied lead pairs with both measurements. Intervals in the main engine use 1,000 paired 1 Mb TSS block bootstrap draws, seed 1729. `all_reported/pip_contrasts.csv` gives paired PIP-bin fold differences for binary tracks across the comparable scan, including zero-CS fits. The measurement mask is common across models. Fold denominators use measured variant–gene–tissue rows.
- Use the primary tables in `review/primary_npmle_vs_susie1.0/`. `changed_leads.csv` lists candidate SNPs, total variation in the two component posteriors and the fraction of absolute redistribution observed by an assay (undefined if both distributions agree). `coverage.csv` summarizes missingness. `slider_sets.csv` retains native purity, convergence metadata and signed summaries. All convergence states remain eligible. Results require the existing scan with 398,256 comparable pairs, 25,875 retained NPMLE CSs, 23,265 matched CSs, 875 changed untied leads and 203 pairs measured for both Siraj leads.
- `classes_vs_shared.csv` compares the posterior excess over local tested background. Shared means one-to-one CS overlap within gene and tissue. The stricter manuscript definition of new requires no retained additive CS and zero overlap with additive sets of any purity. Additional denotes other unmatched slider sets where the slider reports more retained CSs. Disjoint additional CSs share no SNP with a retained additive set. `extra_disjoint_vs_shared_within_region` in the main engine gives the stricter within-region comparison requiring every additive CS to have a match. The generic engine label `new` only requires absence of retained additive CSs at its current purity cutoff. Use `paper_class` for manuscript definitions.
- `strata.csv` separates changed, unchanged and tied leads, CS direction at strict lfsr cutoffs 0.05 and 0.10, and retained groups with no slider CS member in a segmental duplication. The exclusion preserves scores of retained sets. Missing group labels indicate pooling. `negative_vs_positive.csv` directly compares excess scores. Delta sign follows the larger strict posterior sign mass conditional on CS membership. Zero is counted as a possible sign error. `tissue_specificity.csv` contrasts matched and mismatched tissue redistribution, with the control in `mean_reference`. Scores and differences use native units. Multiply differences in binary annotations by 100 for percentage points.
- `recurrent_snps.csv` counts distinct high-purity slider CS members across the full scan. Overlapping CSs use the largest alpha, then the first component. Require the same oriented SNP and gene in at least two eligible tissues, excluding forced-zero and unestimable observations. Require two SNP lfsr calls for recurrence. Conflicting signs are mixed. Average available annotation values over eligible tissues within gene, then across eligible genes, with a single vote per variant. Other eligible variants had zero or one qualifying tissue per gene.
- The secondary review intervals use 1 Mb TSS cluster-robust standard errors with G/(G−1) correction, including shared blocks in the unpaired-group differences. `strata.csv` also gives the equal-block mean and Benjamini–Hochberg q-values within comparison, metric and duplication mask for normal tests with at least ten observed blocks and nonzero standard error. Treat subgroups as exploratory. No allele-frequency, LD or TSS-distance matching is imposed. The tissue and assay results alone cannot establish causal accuracy.

Run the offline tests after extraction and loading the same Python and R modules

```bash
python3 -B script/analysis/slider/expanded_enrichment/test_tracks.py
Rscript --vanilla script/analysis/slider/expanded_enrichment/test_fixture.R
```
