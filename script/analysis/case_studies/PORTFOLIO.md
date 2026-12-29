# Fifteen GTEx cases

Open the [24-page review](../../../plot/analysis/gtex_portfolio_65958480_02/GTEx_cases.pdf) and click a row on the first page. Pages 3–13 contain the nine main cases, pages 14–17 emphasize low prior mass and pages 18–21 show three cases with additional caveats. Page 22 compares PIPs at both leads when available. Pages 23–24 describe the methods and alternatives.

## What was screened

The primary data come from the saved GTEx v8 Slider NPMLE and SuSiE 1.0 comparison, with the unimodal prior as a sensitivity analysis and SNP-first MIX iteration 018 as context. No data were simulated and no models were refitted. No random sampling or convergence filter is applied. The original preparation, globally minor counted alleles, gene-specific candidate lists, normalizations and sample sizes remain those of the [deployed scans](../../maintenance/EM_HISTORY.md). Full donor IDs are unavailable for checking comparability. All tables and plots stay local.

* [Screen counts](../../../summary/analysis/gtex_critical_65958480_01/counts.csv) distinguish high-purity sets, gene–tissue regions and genes. [The audit](../../../summary/analysis/gtex_critical_65958480_01/audit.csv) contains 1,695 NPMLE sets in 1,277 paired regions with at least one CS call. Filter to `called=True` for the 1,307 calls. The wider unpaired screen includes 305 additional calls. Retention requires minimum absolute within-set correlation above 0.50. A call uses CS δ lfsr below 0.05. The large-effect screen tests |lead posterior mean δ| above 0.42 in that same set.
* The strict focal screen adds PIP ≥ 0.50, a unique lead, ten or more donors in every genotype group, zero observed zero counts and no duplicated member in that Slider set. The large-sample, low-tail preference uses at least 300 donors and NPMLE prior probability below 5% at |δ| > 0.3. The 12 strict pairs and this tissue preference have no intersection. Case numbers are an editorial order. Six strict pairs appear as focal rows and a seventh as the small-intestine MDGA1 panel. The other cases deliberately illustrate different questions.
* `prior_agrees` requires two CS calls at the same exact lead with concordant lead δ signs. A blank in an alternative-prior field can also mean the corresponding case was outside the archived plot selection. The 15 focal rows additionally require both SNP calls, unique leads and no focal CS duplication under either prior. Matching uses the SNP ID including its counted allele. Unimodal membership differs in FAM83D and TEKT3. Six focal pairs have recorded iteration caps under both priors. No conclusion depends on treating the two priors as independent evidence.
* The plotted means and group sizes are verified against the archived page marks and numerical tables. `stack` counts coincident printed y positions per panel. Regional density uses both tracks, over 1,000 background marks each and maximum horizontal gap below 5.3% of the track span. Of 1,307 called sets, 698 pass density and stack ≤ 4. CYP4F11 thyroid has a stack of five for the focal lead and six on the neighboring panel. Other genotypes with empty classes cannot supply a three-group diagnostic.
* `display_mean_gap` and `display_median_gap` subtract the midpoint of the two homozygote groups from the heterozygote group. Deleting one plotted point changes one mean. Checking both extremes of each group gives the minimum signed gap over all single deletions. The orientation uses the sign of δ times the plotted endpoint difference. A change in the sign of the endpoint contrast also fails the check. No individual marks are saved in the tables. This checks visual sensitivity with the original adjustment held fixed. It cannot measure refit stability.

## Evidence and caveats

[The index](../../../plot/analysis/gtex_portfolio_65958480_02/case_index.csv) includes the focal lead and CS results from both priors, genotype counts, NPMLE and unimodal 2ΔELL, and the PDF page. The [model table](../../../summary/analysis/gtex_portfolio_65958480_02/models.csv) includes exact membership, low-purity SuSiE sets and cross-tissue additive membership. `mix_additive_pip` is SuSiE 1.0 PIP as recorded in the SNP-first MIX comparison. The MIX PIP column is separate. Never treat missing member PIPs as zero. [SNP profiles](../../../summary/analysis/gtex_portfolio_65958480_02/profiles.csv) use the recurrent high-purity member export, which omits SNPs without repeated membership. The plotted profiles include all estimable member tissues for each of the three illustrated SNPs, including noncalls. Donors may overlap.

Nine focal pairs have native log BFs. ITGAD and KIAA1549L have reconstructed component estimates. The quantity is log(H1/H0) minus log(p1), log(retained eQTL BF fraction) and log(number of tested eQTL SNPs). Use the full regional count and equal SNP weights. Lead log BFs are unavailable for those two and the other four pairs without native exports. The component measure concerns association. It cannot establish a non-additive effect. Treat 2ΔELL as an in-sample regional difference. The [constrained refit plan](primary_refit/README.md) addresses whether a particular departure explains an extra set.

The [colocalization table](../../../plot/analysis/gtex_portfolio_65958480_02/coloc_scope.csv) separates the 135 dual-prior high-purity H4 ≥ 0.80 combinations from the 114 with a corresponding four-model comparison. Match gene, tissue, trait, GWAS signal and GRCh38 lead. The GWAS export strips the final counted-allele suffix. Only ITGAD liver in the 114 passes both CS calls. SPATA32 blood also qualifies in the full 135. The [ITGAD analysis](../../../summary/analysis/gtex_portfolio_65958480_02/itgad.csv) reweights H4 by a factor of 0.01 on the odds scale, holding the other four hypothesis weights fixed. The archived [analysis settings](../../plot/coloc/README.md) require at least 100 common SNPs and 90% mass for each measure. H4 neither identifies the mediating tissue nor tests the shape of the trait effect.

## Reproduce locally

Use Python 3.12 with pypdf, reportlab and Arial or DejaVu Sans. Run from the project root with the archived inputs in place, including the [CYP4F11 overlap table](../../../summary/analysis/cyp4f11_concordance_65958480_01/secondary.csv). Choose fresh identifiers. The following commands illustrate new run IDs. The [manifest](../../../plot/analysis/gtex_portfolio_65958480_02/manifest.csv) links the published files, [source pages](../../../plot/analysis/gtex_portfolio_65958480_02/source_pages.csv) and input checksums.

```sh
python -B script/analysis/case_studies/critical_review.py gtex_critical_65958480_03
python -B script/analysis/case_studies/portfolio.py gtex_critical_65958480_03 gtex_portfolio_65958480_03
python -B script/analysis/case_studies/portfolio_lbf.py gtex_portfolio_65958480_03
python -B script/plot/analysis/gtex_portfolio.py gtex_critical_65958480_03 gtex_portfolio_65958480_03 gtex_portfolio_65958480_03
python -B script/analysis/case_studies/test_portfolio.py gtex_critical_65958480_03 gtex_portfolio_65958480_03 gtex_portfolio_65958480_03
```

## Optional RCC evidence export

The [read-only bundle](../../../summary/analysis/gtex_portfolio_65958480_02/portfolio_lbf.zip) uses the existing [exporter](lbf/README.md) and a separately named copy of the supplementary launcher. It requests 41 reported components in 12 pairs, including the six missing focal pairs, tissue panels and follow-up comparisons. The local report does not depend on it. No job was submitted. From the original project root on RCC after transferring the bundle, run

```sh
unzip -n portfolio_lbf.zip
sha256sum --quiet -c portfolio_lbf/SHA256SUMS && sbatch portfolio_lbf/run.sh
```

Keep the new `summary/analysis/case_lbf_<job_id>/` directory with its completion marker and scheduler record. It is separate from both existing native exports. This step reads the saved fits without rerunning the scan.
