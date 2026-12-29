# GTEx colocalization and changes in the top shared SNP

Open `index.html` after extracting the bundle. The browser starts with the supported Slider NPMLE switches against SuSiE 1.0. It also shows weaker cases, other traits, the unimodal Slider prior and the purity analysis. The PDF and individual plots work without a browser. The primary analysis treats every fit as converged. The original eQTL fit flags are retained in the CSVs for provenance and do not filter rows.

## What counts as a switch

The comparison unit is one gene, tissue, GWAS trait and GWAS component paired with a one-to-one match of two eQTL credible sets. The same GWAS evidence and common variants are used for both fits. H4 is the posterior probability of sharing a causal variant. Given H4, the probability of SNP j is proportional to its eQTL Bayes factor times its GWAS Bayes factor. The highest probability identifies the top shared SNP. The eQTL lead is the highest-alpha variant in the eQTL set before incorporating the GWAS.

For the primary analysis, both models must have H4 at least 0.80 and a unique top shared SNP. A switch means that the two top shared SNPs differ. Exclude tied SNP rankings from the switch denominator. Keep tied eQTL leads as a separate group. Repeat the matching after filtering both models for minimum absolute within-set correlation above 0.5. Never add counts across scopes or priors. Tissues, genes and signals may share loci.

The selected run uses GRCh38, p1 and p2 of 0.0001, p12 of 0.00001, at least 100 common SNPs and at least 90% retained mass for each of eQTL alpha, eQTL BF weights and GWAS BF weights. The existing follow-up checks sample counts. Individual donor identities were unavailable for confirmation. The threshold analysis varies the H4 decision rule and leaves all priors and Bayes factors fixed.

## Reading the tables

- `primary_switches.csv` lists supported NPMLE switches using all reported credible sets, ordered by the lower H4 of the two fits. The four switch indicators check recurrence of the same gene, tissue, GWAS trait and signal with the same two winning SNPs. The same results can recur across analyses.
- `primary_all_switches.csv` includes weak-H4 switches. A change in ranking with little evidence for sharing has limited interpretability. `primary_changed_leads.csv` includes supported comparisons where the eQTL lead changes, even when the top shared SNP stays the same.
- `matched.csv` contains all assessed paired comparisons. `matched_switches.csv` retains switches across the four analyses. `matched_summary.csv` reports the denominator and threshold sensitivity. Filter one scope, prior, lead group, trait and cutoff at a time. The two stratifications are separate.
- Each model's `top_pp` is conditional on H4. Cross-model probabilities evaluate the same SNP under the other fit. The runner-up may be a third SNP. The margin subtracts the true runner-up from the winner. `slider_candidate_gain` is the Slider winner's probability under Slider minus its probability under SuSiE 1.0. `additive_candidate_loss` uses the opposite subtraction for the SuSiE winner. All these CSV values use probability units.
- `switch_annotations.csv` records the measured annotations of each winning SNP in the matched switches. Missing measurements are unknown. A rank change alone cannot establish that either SNP is causal.
- `primary_h4_changes.csv` lists crossings of the H4 threshold. `change_audit.csv` gives the original counts including filtered comparisons. `best_per_gwas_signal.csv` is a separate descriptive screen retaining supported or switched rows from the best component per model. The eQTL component can change in this screen.
- `cs_counts.csv`, `cs_by_trait.csv`, `coverage.csv` and `supported_signals.csv` use individual eQTL set by GWAS signal pairs. Each model therefore has its own eligible denominator. The comparable group excludes unavailable fits. A new Slider set is in a comparable region with zero additive sets. A non-overlapping set has no overlap with any existing additive set. An unmatched overlap has overlap without a one-to-one match. Additional sets are unmatched Slider sets in regions where Slider reports more sets. These classifications can intersect. `primary_unmatched.csv` lists the three unmatched classes with H4 support.
- The combined `run_summary.csv` counts both prior comparisons, including reused SuSiE 1.0 results. Use the method-specific tables above for inference.

## Reproduce locally

Use R 4.2 or newer with data.table, jsonlite and Cairo PNG support. Run from the original project root with a fresh output ID. The source run remains untouched. The driver also accepts the parent directory containing latest_verified.txt. In the extracted bundle the scripts are under `code/`. The large source tables stay in the project.

```bash
Rscript --vanilla script/plot/coloc/report.R slider_fit_npmle_unimod/summaries/followup/both/94cfcce881b98d68571164dbf11a29c1 plot/coloc/slider_94cfcce8_20261222_02
```

The report records source and script checksums in `provenance.txt`. See `script/analysis_slider_npmle_unimod/FOLLOWUP_COLOC.md` in the project for the original calculations and variant overlap checks.
