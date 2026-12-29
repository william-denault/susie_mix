# GTEx scan registry

Run the inventory and layout preview at the project root. For each machine, `layout.csv` records the physical path, organized path and availability. `baseline.csv` lists the original gene files. A missing path stays absent. A present directory may contain only metadata. The raw fit count and successful tissue count are distinct.

| Navigation under results | Source of the fitted objects | Availability on the laptop at reorganization |
|---|---|---|
| `susie_1_0/` | Direct children `results/GENE.rds`, field `susie_add` | Original fits absent. Baseline summaries in `summary/susie_1_0` |
| `susie_mix/iteration_018/` | `results_em/iteration_018/results/GENE.rds`, field `weighted_fit_mix` | Manifest, priors, receipts and descriptive summaries available |
| `slider_npmle/iteration_001/` | `slider_fit_npmle_unimod/current/npmle/iteration_001/results/` | Summary only |
| `slider_unimodal/iteration_001/` | `slider_fit_npmle_unimod/current/unimodal/iteration_001/results/` | Summary only |
| `slider_smooth_uniform/iteration_001/` | `results_slide_prior_smooth_em_2026-11-19/iteration_001/results/` | Summary only. Initialization was 80% smooth and 20% uniform |
| `slider_em_last/` | Latest completed round in `results_slide_prior_em/iteration_summary.csv` | Local history lists 024 complete and 025 partial. Neither fit directory is local |

The baseline files remain at the top of `results/` because the original scan and warm starts read exactly those filenames. The organizer never makes a link from this tree back to its parent.

## RCC inventory of 22 December 2026

The synced `inventory/rcc/review.zip` contains directory totals, script hashes and selected metadata filenames. The table counts regular files **directly in each fit directory**. An entry can be an error record or auxiliary file. Use the manifests and tissue-level audit tables to count usable analyses.

| Scan | RCC entries | Interpretation |
|---|---:|---|
| Original SuSiE | 18,469 | Includes `results/README.md`. Match the 18,468 expected gene names to the MIX manifest. |
| MIX 018 | 18,468 | Preserve round 017 with its 18,468 entries for warm starts. The 018 completion directory has 596 files, consistent with 298 pairs of CSVs and receipts. |
| Slider NPMLE | 18,268 | Check the five entries beyond the expected 18,263 against `current/manifest.rds`. |
| Slider unimodal | 18,267 | Check the four entries beyond the expected 18,263 in the same way. Both priors share `current/fit_audit.csv`. |
| Smooth plus uniform 001 | 18,101 | There are 18,051 files under `completed/` and 18,050 included genes in the local file audit. Keep round 000 and its 18,263 fits as the starting state. |
| Slider online EM 025 | 18,263 | **Candidate for the last complete round.** RCC has all 61 batch histories and 18,263 receipt entries. Round 026 has only 600 result files across two batches. Earlier 000–024 result directories are empty. |

The laptop's round 024 status is stale relative to the RCC archive. Check the RCC iteration ledger and committed batches before labelling round 025 final. Preserve partial round 026 separately. The paired smooth-versus-online summary is in `summary_slider_em/prior_sensitivity_001_vs_025/`. See [EM history and replay](../script/maintenance/EM_HISTORY.md) for read-only checks, storage decisions and dependencies.
