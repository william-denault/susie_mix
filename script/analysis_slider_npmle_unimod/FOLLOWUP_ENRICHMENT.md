# Functional enrichment

## How this relates to Wang et al.

The [Nature Genetics study](https://www.nature.com/articles/s41588-024-01896-3) asks whether functional annotations are more common at higher PIP. We use its [Methods definition of fold enrichment](https://pmc.ncbi.nlm.nih.gov/articles/PMC11525184/).

    fold = (annotated pairs in bin / measured pairs in bin)
           / (annotated pairs over all bins / measured pairs over all bins)

Read `all_reported/primary_npmle_vs_susie1.0/pip_contrasts.csv` first. Each comparable variant–gene pair counts once within a tissue, including those from fits reporting no CS. A pooled observation is a variant–gene–tissue combination. Both models use the same tested variants and measurement mask before splitting by their own saved marginal PIPs. Bins start at 0, 0.001, 0.01, 0.1, 0.5 and 0.9 and exclude the upper endpoint. Exact 1 has its own bin. The choice of bins is specific to this comparison. `delta_fold` is Slider minus SuSiE 1.0. `delta_fraction` is the corresponding difference in raw fractions. High fold in a sparse bin can be unstable. Inspect hits and measured counts as well as the ratio.

The pooled 95% intervals on the fold difference resample genomic loci jointly, including the background. An interval requires at least two contributing loci per model and at least 90% finite draws. Per-tissue rows are descriptive. `pip_enrichment.csv` gives the two profiles separately. Continuous tracks are excluded from this binary calculation and remain eligible for component scoring. See `pip_annotation_audit.csv`, `regions.csv` and `run_summary.csv` for coverage.

This adapts the paper's statistic to a direct model comparison. The paper also uses combined FINEMAP/SuSiE evidence, gene-specific VEP consequences, UniProt protein annotations and numerator standard errors. We preserve the two model PIPs separately and use paired locus uncertainty. For VEP annotations, supply one binary file per consequence with `gene,snp,value` and allow several consequences for the same pair. These annotations and the paper's QTL cohort are outside the starter panel. The additional CS and changed-lead comparisons below measure a different aspect of prioritization.

## Assay validation in the published MPRA panel

The combined GWAS launcher fetches the [authors' public MPRA results](https://japan-omics.jp/downloads). For a standalone enrichment run with MPRA, use the following commands from the project root.

```bash
python3 script/analysis_slider_npmle_unimod/prepare_mpra.py --root data/slider_enrichment_coloc
bash job/slider_followup.sh submit enrichment
```

The script preserves the original files and verifies their SHA-256 hashes. It writes `mpra_annotations.csv` separately from `annotations.csv`. The standalone follow-up uses the MPRA manifest if present. Use `FU_MPRA=1` to require it or `FU_MPRA=0` to omit it. The input has 10,285 measured K562 sites and 10,156 HepG2 sites. Of these, 10,215 and 10,088 respectively have compatible GRCh38 allele syntax before matching to GTEx. The remaining symbolic or dash-coded variants are retained in the audit under `derived/annotations/mpra/`. The track names ending in `tier1` count only the strongest tier and `tier12` combine tiers 1 and 2. Only measured negatives count as zero. The hit-only supplementary table is insufficient to reconstruct this denominator.

K562 is paired with Blood and HepG2 with Liver as cell-line proxies. These assays targeted selected variants, so their rates apply only to assayed sites present in comparable fits. They cannot establish a genome-wide validation rate. See `mpra_hit_rates.csv` for fractions by model, cell line, tier and PIP bin. Here each assayed variant votes once per tissue, using the maximum PIP across the same eligible genes for each model. `mpra_unique_variants.csv` shows those maxima and how many genes contributed. The maxima may come from different genes. Use `pip_contrasts.csv` for the variant–gene analysis and `enrichment_pairs.csv` for matched components. Sparse assays can leave very few components with sufficient measured mass. Check coverage before drawing conclusions.

## Prepare a public starter panel

The full archive includes this panel. For the code-only ZIP, run once on a machine with internet access and Python 3. The helper uses
only the standard library and downloads three public tables from the
[UCSC hg38 database](https://hgdownload.soe.ucsc.edu/goldenPath/hg38/database/).
It sends no study data. Choose a directory without an existing
`annotations.csv` or existing UCSC input folders.

```bash
python3 script/analysis_slider_npmle_unimod/prepare_followup_tracks.py data/slider_enrichment_coloc
```

This writes `annotations.csv`, retains the downloaded archives and extracts
plain BED3 intervals. Keep the `raw/` and `derived/` directories with the manifest when moving
the inputs to RCC. `raw/annotations/ucsc_hg38/provenance.csv` records URLs, dates, row counts
and SHA-256 digests for the downloaded and derived files. These hashes
identify your snapshot. The upstream filenames may change contents.

| Annotation | Meaning of membership |
|---|---|
| `dnase_cluster_pooled` | [ENCODE DNase clusters](https://genome.ucsc.edu/cgi-bin/hgTrackUi?db=hg38&g=wgEncodeRegDnaseClustered) across cell types. Use tissue-specific peaks for tissue-matched validation. |
| `phastcons_100way_element` | [UCSC 100-way conserved elements](https://genome.ucsc.edu/cgi-bin/hgTrackUi?db=hg38&g=cons100way). Supply per-base phyloP or phastCons separately for continuous scores. |
| `segmental_duplication` | [UCSC segmental duplications](https://genome.ucsc.edu/cgi-bin/hgTrackUi?db=hg38&g=genomicSuperDups). Enrichment can reflect mapping difficulty or structural complexity and cannot establish a donor's structural genotype. |

All three use the same intervals in every tissue. One means the variant
position falls in a listed interval and zero means it falls outside.
Zero does not establish biological inactivity. Add separate tracks for MPRA
measurements, independent eQTLs, structural variants or functional consequences.
Use `missing=unknown` whenever absent variants were untested.

## Read the comparisons

Start with `enrichment_contrasts` and select `tissue = All tissues`. Read each
annotation and Slider prior separately. Both comparisons reuse the same
additive fits. Pooling their additive rows would count the baseline twice.

| Question | Contrast | Read first |
|---|---|---|
| Does Slider move probability toward functional variants on shared signals? | `paired_shared` | `delta_A` and its interval |
| Does the shift concentrate in signals with a different lead? | `paired_changed_lead`, `paired_same_lead` | `delta_A`, then `delta_lead` and the gain and loss counts |
| What changes across all CSs from comparable fits? | `slider_vs_additive_comparable` | `delta_excess` and both CS counts |
| Are additional Slider CSs more enriched than shared Slider CSs? | `additional_vs_shared`, `clean_additional_vs_shared` | `delta_excess` and its interval |
| Which findings drive that comparison? | `new_vs_shared`, `non_overlapping_vs_shared`, `unmatched_overlap_vs_shared` | `delta_excess` and both locus counts |
| Do extra disjoint signals differ from the shared ones in their own regions? | `extra_disjoint_vs_shared_within_region` | `delta_A` and the number of regions |

Each difference is left minus right. For `paired_*` rows the left model is Slider
and the right is additive. For the last three rows both groups use Slider.
The within-region analysis pairs group means within gene and tissue, so
the background cancels. For each metric it requires data on all contributing
signals in the region. The counts on that row refer to regions.
Use `enrichment_summary` to see whether each group is itself enriched above
its local background. A positive contrast can occur even if both groups
have negative enrichment.

## Scoring

`enrichment_signals` reports every CS and annotation. For a complete annotation,
`full_A` is the sum of component alpha times annotation over **every SNP tested
by the model**, including SNPs outside the CS. `enrichment_pairs` gives both
component scores and their difference, `delta_A`. On matched signals this is
the sum of (Slider alpha minus additive alpha) times annotation. The lead
comparison uses annotation at the two component leads. Ties stay in the
posterior analysis and drop out of changed versus unchanged lead strata.

For incomplete assays, keep unassayed variants missing and encode measured
negatives explicitly as zero. `mass` is the posterior probability covered by
observed values. `score` divides the measured weighted sum by this mass when
positive and at least the configured threshold (default 0.8). `full_A` and
`delta_A` are missing unless all tested variants have measurements.
`delta_score` compares the two assay-conditional scores and requires both in
paired rows. On sparse assays this can select a small, atypical subset.
Inspect `n_annotated`, `n_tested`, `mean_mass`, `n_full` and `n_score`.
Lead comparisons require the relevant untied leads to be assayed.
`n_lead_gain`, `n_lead_loss` and `n_lead_equal` count positive, negative and
zero changes among eligible matched pairs. A larger value indicates more
support only when the annotation is oriented that way.

`background` is the unweighted mean annotation over measured variants in
the tested window. `excess` is score minus background. For binary annotations
`fold` divides the mean score by the mean background on the same eligible CSs.
It is missing when this denominator is zero. If binary labels are unspecified,
the code infers them from observed 0/1 values. Interpret continuous scores
using differences. Region-specific background cancels in paired differences.
It helps account for local annotation availability across groups but leaves
possible confounding by allele frequency, LD, distance to TSS and assay design.

## Denominators and uncertainty

`all` retains unpaired fits. `comparable` excludes them. Each eligible CS
has equal weight. Signals without an additive counterpart have no paired
change. The comparison across all comparable fits includes discoveries and
losses, so it can differ from the paired result. `additional` includes
unmatched Slider CSs in regions with more Slider than additive CSs.
`clean_additional` also requires every additive CS to have a match.
`any_overlap` includes unselected split or merge overlaps. These strata
can intersect. Missing groups do not generate zero estimates.

Pooled 95% percentile intervals (`_low`, `_high`) resample genomic loci,
keeping their genes, tissues and CSs together. Both sides use the same
locus multiplicities. Tissue rows are descriptive. An interval requires
at least two contributing loci per side, bootstrap enabled and at least
90% usable draws. Check the metric-specific `loci_full`, `loci_score` and
`loci_lead` counts. Few-locus intervals are unstable. Intervals are pointwise
and do not adjust for examining multiple annotations, tissues or strata.
