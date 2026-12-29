# Scaling functional enrichment and colocalization for the GTEx manuscript

The primary comparison is SuSiE Slider NPMLE versus SuSiE 1.0. Keep the unimodal prior and MIX as sensitivities. Use all convergence statuses. Treat the current three GWAS and the assay check below as exploratory. Freeze the next endpoints, inclusion rules and trait list before examining which model the new data favour.

## What the current data can answer

The manuscript compares 398,256 gene–tissue pairs across 27 broad GTEx tissues. The 23,265 high-purity matched signals include 875 changes among 17,175 pairs with untied leads. Those changes span 504 one-megabase TSS blocks. Pooled DNase posterior mass rose by 0.56 percentage points in the changed group (95% interval −0.11 to 1.22), and by 4.40 points (0.17 to 8.62) in its 66 CS calls at lfsr below 0.05. The latter estimate falls to 2.03 (−0.76 to 4.81) in the 114 calls at 0.10. See the [paired DNase estimates](../../../enrichment/comparison/lead_dnase_65958480_02/mass.csv). Use new annotations to test this observation.

The [later complete RCC export](../../../enrichment/comparison/mix18_followup/e1997c7d83caa2c6e82a0fcef191cbf6/20261225T224609_2437963/tables/cs/cs_membership.csv) supersedes the partial local classification at CS lfsr below 0.10. Among 845 negative and 1,189 positive calls, the negative-minus-positive phastCons excess was +3.22 points. Joining these calls to `enrichment_signals.csv` by gene, tissue, CS, component and locus and excluding the previously identified 1 Mb TSS block `chr2_48` reduced it to +0.31 points. Equal weighting of TSS blocks within each sign gave +0.14 points. No new RCC run is needed for this threshold.

### Experimental coverage

I matched the GTEx arm of the [Siraj et al. MPRA](https://www.nature.com/articles/s41586-026-10121-6) to the changed leads using the [processed data](https://doi.org/10.5281/zenodo.15297965). This arm has 148,805 distinct variant IDs with 134,772 autosomal SNVs retained after remapping. The pilot uses finite cross-cell-line allelic effects and the archived `emVar_meta` flag. It excludes other study arms, which can have different measurements for the same SNP. The earlier Wang panel was restricted to Blood and Liver proxies. Its three measured pairs and the 203 in this pilot have different cell and tissue coverage.

| NPMLE versus SuSiE 1.0 | Count |
|---|---:|
| Both changed leads measured | 203 of 875, spanning 171 genes and 146 TSS blocks |
| Only the NPMLE lead measured | 141 |
| Only the additive lead measured | 129 |
| Neither measured | 402 |
| Among the 203, only NPMLE flagged / only additive flagged | 43 / 33 |
| Both flagged / neither flagged | 13 / 114 |
| Among the 203, CS lfsr below 0.05 / 0.10 | 16 / 28 |

The paired difference was +4.93 percentage points (95% interval −3.55 to +13.40). This uses a cluster-robust standard error of the paired mean over TSS blocks with the G/(G−1) correction and a normal interval. The screen used a panel partly selected by GTEx fine-mapping. It provides an experimental readout of allelic activity conditional on selection. It cannot validate heterozygote behaviour or establish genome-wide superiority. Before publication, reconcile the archived flag with the final paper's activity filters and reanalyse cell lines individually. Coverage of the two leads says nothing about coverage of the full posterior.

### GWAS coverage

The paired screen below holds the GWAS signal fixed and requires only the two primary expression models. The four-model manuscript comparison instead has 3,746 assessable rows, including 3,069 platelet rows, with 94 jointly supported and 92 unique rankings. Keep these denominators separate. See the [four-model results](../../../summary/analysis/mix18_65958480_v3/fixed_coloc.csv).

| Paired high-purity comparison | Count |
|---|---:|
| Candidate matched eQTL × GWAS components | 23,041 |
| Failed the GWAS common-SNP mass check first | 11,882 |
| Failed the eQTL mass check in either model after passing GWAS coverage | 7,328 |
| Assessable in both | 3,831 |
| Both H4 probabilities at least 0.80 | 97 |
| Also unique top shared SNP in both analyses | 95 across 39 TSS blocks |
| Of those, changed eQTL lead / changed top shared SNP | 7 / 3 |

Holding both marginal per-SNP priors at 0.0001, the count of switches among supported pairs with unique rankings was 3/95, 2/78 and 0/33 for shared priors of 0.00001, 0.000005 and 0.000001. The script rescales only the H4 weight in the saved five-hypothesis posterior. Rankings conditional on H4 stay fixed. A change of eligibility can change the reported count. Repeated tissues and overlapping windows reuse GWAS data.

## Suggested analysis order

1. **Freeze a tissue map and compare all matched components.** Score [ENCODE regulatory elements](https://screen.encodeproject.org/index/about) and accessibility for all defensible GTEx tissue matches. Record missing matches. Distinguish promoter and distal enhancer activity. Start with muscle, blood vessels, thyroid, blood, skin, nerve and adipose tissue, which together contain 461 changes. Use the full component probability difference weighted by the annotation. Compare the appropriate tissue with prespecified mismatched tissues of similar coverage to distinguish specificity from generic promoter enrichment. Weight loci equally as a sensitivity and resample genomic blocks jointly across tissues and models. Report changed, unchanged and tied leads separately.
2. **Test experimental and external agreement.** Use both-measured MPRA pairs, report continuous absolute allelic effects, and assess posterior redistribution conditional on adequate measured mass in both models. Retain the current 80% component rule and also measure how much of the absolute change in SNP probabilities is assayed. Treat unmeasured variants as missing. Use the same measurement mask for [Wang-style PIP profiles](https://www.nature.com/articles/s41588-024-01896-3). Evaluate gene–SNP agreement in [eQTL Catalogue](https://www.ebi.ac.uk/eqtl/Data_access/) cohorts independent of GTEx, checking tissue, tested status and donor overlap. An external additive eQTL panel can corroborate localization while being less sensitive to nonadditive signals.
3. **Separate discovery from reranking.** Compare shared CSs, disjoint additional CSs, other additional CSs and genuinely new CSs under the manuscript definition. Preserve low-purity additive overlaps, additive-only losses and other unmatched sets in separate rows. Use within-region comparisons when possible. For unmatched sets use controls matched on tissue, MAF, LD, distance to TSS and testability. Show both unadjusted and CS-size-adjusted estimates. Keep signs, recurrence and lfsr below 0.10 exploratory. Examine the influence of segmental duplications, few minor homozygotes and single high-contribution loci. Control the false discovery rate across secondary annotation and tissue tests.
4. **Improve assessability before scaling.** Audit component mass lost outside cis windows separately from missing or filtered SNPs, ambiguous strand, allele mismatches and LD exclusions. Resolve orientation only with adequate reference evidence. Keep the 100-SNP and 90% mass requirements. Reproduce held-overlap results and compare yield on a high-density cohort-matched LD pilot. Reuse the existing RCC raw/derived/run separation under `data/slider_enrichment_coloc` and give each batch a new manifest and identifier.
5. **Extend the panel in batches.** Start with 12 further registry traits, for example LDL, HDL, triglycerides, HbA1c, CAD, eGFR, ulcerative colitis, eosinophil count, lymphocyte count, ALT, TSH and schizophrenia. Check source versions, effective sample size and LD suitability before inclusion. The current [registry](../../analysis_slider_npmle_unimod/GWAS_GUIDE.md) lists 47 automatic IDs including the original three. Report yield per trait family and per distinct genomic locus before expanding to the rest. For a larger standardized panel, consider [Pan-UKB](https://pan.ukbb.broadinstitute.org/downloads/index.html) ancestry-specific statistics and [matched signed LD](https://pan.ukbb.broadinstitute.org/docs/ld/index.html). Extract [regional Hail submatrices](https://pan.ukbb.broadinstitute.org/docs/hail-format/index.html) in GRCh37, harmonize variants to GRCh38 and validate allele orientation. The EUR matrix is about 14 TB. A whole-matrix transfer to RCC would be inefficient. Public CS-only lists or marginal PIPs alone cannot supply the absolute component Bayes factors used here.
6. **Track the shared SNP explicitly.** For new large runs, fine-map each GWAS region once and key its signals by release, trait, locus and component. Map them to overlapping eQTL windows with the full original component denominators. Benchmark this change against the gene-window workflow first. Use [multiple-signal colocalization](https://journals.plos.org/plosgenetics/article?id=10.1371/journal.pgen.1009440) to report continuous H4 shifts, both gains and losses, and differences in the distribution of SNP probabilities conditional on H4. For each switch show the two SNPs' probabilities under both models, the runner-up margin, LD, prior sensitivity, recurrence and external support. Keep unassessable comparisons separate. Count distinct loci and resample them with all traits and tissues together. A simulated shared-versus-distinct causal SNP benchmark with empirical LD would quantify accuracy and false sharing where truth is known.

A useful stopping criterion is the precision of the switch rate over independent loci and the number of independently corroborated changes. A large nominal trait count alone does not supply that information.

## Reproduction

Run the following from the project root with Python 3.9 or later and choose a fresh destination.

```bash
python3 -B script/analysis/slider/scale_pilot.py enrichment/comparison/scale_pilot_65958480_02
```

[MPRA table](../../../enrichment/comparison/scale_pilot_65958480_01/mpra.csv) · [Colocalization table](../../../enrichment/comparison/scale_pilot_65958480_01/coloc.csv) · [Input hashes](../../../enrichment/comparison/scale_pilot_65958480_01/sources.json)

The offline audit reads the original compressed `data/preprocess/mpra_meta.txt.gz` member of Zenodo record 15297965, `data_preprocess.zip`. It uses the [UCSC hg19 to hg38 chain](https://hgdownload.soe.ucsc.edu/goldenPath/hg19/liftOver/) for unique single-base mappings and complements reverse-strand alleles before exact chromosome, position, REF and ALT matching. No rsID-only or swapped-allele matches are accepted. It checks the 875 NPMLE and 865 unimodal pairs against the original enrichment run. The analysis reads only public assay summaries and saved local results. It does not refit models or submit jobs.
