# Publication simulation plotting

This is the dedicated plotting source folder, added on 26 November 2026.
It preserves the current publication calculations and styling. The previous
sources under `publication_plots/script/sim/` and their entry point are still
present and unchanged. Prefer this folder for future publication plot edits.

## Generate all publication figures

From the repository root in R:

```r
source("script/simulatio_script_plot/generate_publication_plots.R")
```

You can also open that file in RStudio and click **Source**, or run:

```sh
Rscript --vanilla script/simulatio_script_plot/generate_publication_plots.R
```

The entry point finds the repository from its own location. Required packages
are `ggplot2` and `patchwork`; `ragg` is optional. It rebuilds summaries from raw
checkpoints when needed, without fitting models.

- Inputs: the 600 `.RData` checkpoint files directly in `simulation_results/`.
  This is the user's copy of the archived `slide_prior_v1/chunks/` files.
- Outputs: `plot/sim_plot/`, including PDF and PNG panels.
- Main figure: `plot/sim_plot/figure1/main_simulations.pdf` and `.png`.
- Derived summaries: `plot/sim_plot/summary_cache/`, ignored by Git.
- Running the entry point refreshes files at that output location. To preserve
  all existing figure files, pass a new output directory as shown below.

For an explicit input or output location:

```r
options(susie.publication.autorun = FALSE)
source("script/simulatio_script_plot/generate_publication_plots.R")
figures <- generate_publication_figures(
  input_dir = "simulation_results",
  output_dir = "output/publication_figures_preview"
)
figures$figure1$figure  # Editable patchwork object
```

`input_dir` contains raw checkpoints, without an additional `chunks/` level.
The first run reads the entire collection (about 31.5 GiB) to regenerate
`metric_summary.csv`, `roc_counts.rds`, and `pip_calibration_seed_counts.rds`.
Later runs reuse the derived cache if input filenames, sizes and modification
times, aggregation source hashes, and summary hashes are unchanged. Pass
`rebuild_summaries = TRUE` to force a rebuild. Existing archived checkpoints,
publication inputs and old figures are preserved.

An optional Python standard-library command builds the same cache using
independent R processes, useful for the initial large rebuild:

```sh
python script/simulatio_script_plot/rebuild_parallel.py --rscript /path/to/Rscript --workers 8
```

Then run the normal R entry point to draw the figures. This parallel command
uses `simulation_results/` and `plot/sim_plot/summary_cache/`, keeps its logs and
intermediate counts under a new `tmp/publication_parallel_*/` directory, and
checks that disjoint batches cover the complete input directory. No files are
deleted. The normal R entry point can rebuild without Python.

## Which simulations these figures use

| Setting | Publication selection |
|---|---|
| Individuals per dataset | 500 |
| Scheduled replicates per allocation/PVE | 400; usable counts vary |
| True causal SNP count K | 1, 2, 3, 4 |
| Fitted upper bound L | 10 |
| PVE | 10%, 20%, 30%, 40%; 5% excluded |
| Methods | SuSiE, SuSiE-mix, SuSiE-slide-prior |
| Display labels | SuSiE, SuSiE-MiX, SuSiE-slide |
| Generating effects | Additive, recessive, dominant, partial recessive, partial dominant |
| Partial-effect delta | -0.5 and +0.5 |
| Finite slide prior | Fixed uniform probabilities on 17 points from -1 to 1 |

The plotted label **SuSiE-slide means the finite-prior SuSiE-slide-prior**.
The older continuous-slide and initialized-additive fits are excluded.
There are 25 scenario families and 120 allocations for K=1:4, across four PVEs.
These inputs do not use the newer n=250/300-replicate benchmark.

The previous three compact publication inputs had matching MD5 hashes with both:

- `archive/simulations_before_n250_2026-10-23/publication_plots/input_data/`
- `archive/simulations_before_n250_2026-10-23/simulation results/slide_prior_v1/figures/`

The raw provenance is the archived `slide_prior_v1` run. Keep it. The separate
archived `simulation results/chunks/` contains the older two-method benchmark.
The new publication entry point derives its summaries from `simulation_results/`;
it does not read old summaries or raw files from the archive. The preserved
`publication_plots/input_data/` and `publication_plots/figures/` are comparison
references for validating the new output.

The selected archived audit reports 191,698 usable datasets, 36 errors, and one
partially saved condition (134 of 400 replicates): dominant + partial recessive
+ partial dominant, counts 1/1/2, K=4, PVE=10%. These are the saved counts;
no missing simulations were filled in. See `../../REPO_CLEANUP_AUDIT.md`.

## Files to edit

| File | Purpose |
|---|---|
| `generate_publication_plots.R` | Entry point; inputs and output defaults |
| `prepare_publication_summaries.R` | Input/cache checks and rebuild selection |
| `rebuild_publication_summaries.R` | Preserved raw-checkpoint aggregation and batch combination |
| `rebuild_parallel.py` | Optional parallel cache rebuild; no third-party Python packages |
| `simulation_metric_helpers.R` | Preserved CS metric and interval calculations |
| `plot_publication_simulations.R` | Supplementary panel layout and exports |
| `main_manuscript_fig1.R` | Six-column main figure |
| `publication_plot_helpers.R` | Method labels/colors, selection, consistency checks and pooling |
| `simulation_plot_helpers.R` | Shared axes, curves and calibration calculations |
| `simulation_design.R` | Preserved effect/scenario definitions used by the panels |
| `verify_publication_plots.R` | Compare all plotted tables and Figure 1 against the previous publication data |
| `verify_plot_files.py` | Compare PNG pixels and PDF content/rendering with preserved figures (Pillow; pdftoppm when needed) |

Figure 1 uses pure additive, recessive and partially recessive scenarios.
Columns A-C show calibration at 10% PVE; D shows power versus empirical FDR
at 30% PVE; E-F show CS purity and size at 30% PVE. Calibration and power/FDR
pool K=1:4. Source hashes and plotted data accompany the exports.

The power panels in S10–S14 use the full 0–1 scale. In S15–S19,
each PVE column shares a range across its five rows. Its header gives the
range, rounded outward in steps of 0.05 to include all power estimates
and confidence intervals. The historical `_zoom_075_1` filename suffix
is retained for manuscript compatibility. The current ranges are recorded
in `publication_settings.rds` under `power_zoom_limits`.

The root `generate_sim_figures.R` remains the separate n=250 analysis entry
point. Do not use it to regenerate these n=500 publication snapshots.

## Verify regenerated results

From the repository root, after generating the figures:

```r
source("script/simulatio_script_plot/verify_publication_plots.R")
```

This writes `plot/sim_plot/data_equivalence.csv`, comparing the selected metrics,
threshold counts, pooled curves, calibration and Figure 1 data/settings against
the preserved publication inputs, with numeric tolerance 1e-12. Paths and source
hashes naturally differ after relocation and are excluded from data equality.

```sh
python script/simulatio_script_plot/verify_plot_files.py
```

This writes `plot/sim_plot/file_equivalence.csv`. PNGs are compared pixel for
pixel. PDFs are compared after removing date/ID metadata; if bytes still differ,
`pdftoppm` renders them for pixel comparison. Reference files are never modified.
Use repeated `--reference PATH` arguments to compare additional prior exports.
The ten power panels have updated titles and the five expanded views have
new scales. These ten PDF and PNG pairs will differ from the frozen figures
in the historical pixel comparison. The numerical table comparison still
uses the original frozen values.

The 26 November 2026 full rebuild from all 600 relocated checkpoints passed:
34/34 PNGs matched exactly; 33 PDFs matched after metadata normalization and
the main PDF rendered identically at 96 dpi. All plotted tables matched within
1e-12, and the numeric Figure 1 data/settings were unchanged. Both the preserved
publication outputs and the earlier scratch export were used as references.
