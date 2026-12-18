# Does Slider change the SNP favored by colocalization?

Start with `coloc_switches`. Select `comparison = matched`, `supported_switch = TRUE`
and `changed_lead = TRUE`. These rows identify an overlapping pair of eQTL
signals with different eQTL leads, different top SNPs conditional on H4 and
support for H4 in both fits. Inspect `additive_top_pp`, `slider_top_pp` and
each SNP's probability under the other model. A close race can change the
winner with little redistribution of probability. `follows_both_leads` asks
whether each model's top shared SNP coincides with its own eQTL lead.

* **coloc_pairs** includes every reported eQTL CS crossed with each available
  GWAS signal for the gene. A new Slider CS can have substantial H4 support
  even when there is no additive component to compare against. In that case
  there is no paired change. Use `class`, `additional`, `clean_additional`,
  `converged` and `status` here. See `coloc_audit` for exclusion counts.
* **coloc_changes** contains two separate analyses. `matched` holds the
  matched eQTL signal and GWAS component fixed. `best_per_gwas_signal` selects
  the eQTL CS with highest H4 within each model for the same GWAS component.
  This descriptive screen can reveal an extra or disjoint signal taking
  priority. Check `same_pair` and `slider_class`. It requires both models to
  have CSs, all components to pass QC and one winner per model. A maximum
  over more CSs has more opportunities to be large. Never pool these two
  analyses or interpret the maximum as a gene-level posterior.
* **coloc_summary** and **coloc_change_summary** count comparisons by
  Slider prior and trait. Use `group` to compare shared, non-overlapping,
  new and additional CSs. Groups overlap. The shared changed-lead and
  same-lead subgroups exclude tied eQTL leads and switches between different
  components. `delta_H4` is Slider minus additive. Gain and loss refer to
  crossing the H4 threshold in either direction. For the rate of switches
  among supported comparisons, divide `supported_switches` by
  `supported_unique_tops`. Counts include repeated genes and tissues.
  Each Slider comparison has its own additive rows.

## Obtain GWAS components

With no existing GWAS fits, use [the RCC download and fine-mapping workflow](GWAS_GUIDE.md). Its collected `gwas.csv` uses `format=susie_rss`. It provides the same component Bayes factors to additive SuSiE 1.0 and both Slider analyses. Each GWAS component includes the full analyzed SNP list, including SNPs outside its credible set.

### Optional reuse of an existing EM GWAS SuSiE run

Run this on the machine where the frozen GWAS files will stay accessible.
Replace the two example paths. Python 3 uses only its standard library.

```bash
python3 script/analysis_slider_npmle_unimod/index_followup_gwas.py \
  /path/to/frozen_job/analysis_001 data/slider_enrichment_coloc
```

The importer reads `frozen_job/cases.csv` and finds
`analysis_001/<trait>/<case_id>/susie/gwas_bfs.rds`. It writes absolute
paths into `gwas.csv` and lists each candidate in `gwas_index_audit.csv`.
Use a fresh input directory if switching sources. Identical reruns are safe.
When multiple nonempty files exist for a gene and trait, select the widest
requested window from `frozen_job/regions.csv`. Break ties by the first
case ID in lexical order. Use the same ID rule if region metadata is absent.
The R analysis checks BF contents and overlap.

The audit preserves failures from `analysis_001/audit.csv` when available.
The original workflow saves GWAS BFs before testing the EM pair, so even an
unassessed EM comparison can provide usable GWAS evidence. No previous
eQTL results or H4 scores enter the new calculation. The imported GWAS panel
is still limited to the previously screened genes and available traits.
Inspect missing files, empty files and LD failures before interpreting the
scope. ABF-only analyses provide no SuSiE components for this importer.

## Calculation and safeguards

The [multi-signal coloc approach](https://doi.org/10.1371/journal.pgen.1009440)
is applied to individual signal pairs. Each pair uses absolute natural log
Bayes factors from the full fitted components. Slider has already averaged
over its fixed delta prior. Supply a fixed GWAS component over its full
fine-mapped region. PIPs, normalized SNP probabilities and lead-only tables
do not provide the required absolute evidence.

For eQTL and GWAS Bayes factors $A_j$ and $B_j$ on the common SNPs,
normalize the following weights to obtain H0 through H4.

$$
1,\quad p_1\sum_j A_j,\quad p_2\sum_j B_j,\quad
p_1p_2\sum_{j\ne k} A_j B_k,\quad p_{12}\sum_j A_j B_j .
$$

H3 means distinct causal variants and H4 means a shared variant. Conditional
on H4 the SNP probabilities are proportional to $A_j B_j$. The top SNP
is left missing for ties within 1e-10 on the log scale. Component H4 scores
within 1e-12 of the maximum count as tied in the best-signal analysis.
`coloc_switches` includes weak-H4 switches for inspection. A high conditional
SNP probability alone gives little information about whether sharing occurs.

Defaults use uniform per-SNP priors `p1 = p2 = 1e-4`, `p12 = 1e-5`, at least
100 common variants, retained mass of at least 0.90 and H4 support of at
least 0.80. Check sensitivity to the shared prior before interpreting gains
or losses. A region with SNP count times either marginal prior at least one
is flagged for smaller priors. Retained mass is checked against the full
window separately for the native eQTL alpha, uniform-prior eQTL BF weights
and uniform-prior GWAS BF weights. Paired comparisons require identical
SNP sets in the two eQTL fits. Explicit legacy unordered-allele records
can match in either order. Ambiguous matches stay outside the intersection
and remain in the coverage denominator.
