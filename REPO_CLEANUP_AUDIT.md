# Repository cleanup audit — 26 November 2026

Every existing local file and Git reference has been preserved. No files were
deleted or moved by these changes, and no commits or pushes were made. After
the initial audit, the user explicitly requested index-only untracking:
**62,925 entries under `tmp/` and `output/` are now staged for removal from Git**.
A before/after inventory confirmed that all **59,814 existing local files** in
those two folders retained their paths, sizes and modification times. There
are zero remaining tracked entries under either directory. Git's staged `D`
status describes repository removals; the local files remain on disk.

## Current publication inputs versus current RCC jobs

The current publication workflow explicitly restored n=500 inputs in commit
`a9e457d11` (26 October). Its three compact inputs match the archived
`slide_prior_v1/figures/` summaries and archived publication snapshots byte for
byte. The raw provenance remains the archived `slide_prior_v1` run. The user
subsequently placed 600 checkpoints (31.52 GiB) directly in `simulation_results/`;
their filenames and sizes match the archive's 600 chunk files. The dedicated
plotting entry point now rebuilds summaries from this new location and writes
to `plot/sim_plot/`. Original archive files and publication snapshots remain.

| Setting | Publication figures | Current generated RCC benchmark |
|---|---|---|
| n | 500 | 250 |
| Scheduled replicates | 400 | 300 |
| True causal count K | 1-4 selected | 1-5 |
| Fitted L | 10 | 10 |
| PVE | 10%, 20%, 30%, 40% | 10%, 20%, 30%, 40% |
| Selected/fitted methods | SuSiE, SuSiE-mix, SuSiE-slide-prior | Same three |
| Effect types | Five, with at most three types per allocation | Same five |
| Allocation/PVE conditions | 120 x 4 = 480 | 225 x 4 = 900 |
| Input/output location | `simulation_results/` -> `plot/sim_plot/` | `simulation results/n250_r300_v1/` |

The archived source also fitted continuous SuSiE-slide and SuSiE-init-slide and
included 5% PVE. These are filtered out of the publication selection. The
publication figure label SuSiE-slide refers to the finite-prior method, using
17 uniformly weighted delta values between -1 and 1, without prior-weight EM.

The selected archive audit has 191,734 saved datasets, 191,698 included and 36
errors, with no duplicate records. One condition is partial: dominant + partial
recessive + partial dominant, counts 1/1/2, PVE=10%, has 134 saved/included
replicates instead of 400. Other selected files have 400 saved records. Thus
400 describes the scheduled count, not a universal usable count.

`script/sim/jobs_slide/manifest.csv` currently contains 900 n=250 jobs with
schema 4 and 300 replicates each. The local root `simulation results/` directory
was absent at inspection, so completion of those RCC results cannot be inferred
from the synchronized scripts and job logs. No remote RCC inspection was done.

The neighboring manuscript checkout is not fully synchronized with this plotting
workflow: `Science-SuSiE-mix/susie_mix_manuscript.tex` still describes the older
two-method, 55-allocation n=500 benchmark with K=1:5; `science_template.tex`
references five-method calibration figures. Neither was changed. The n=500,
three-method, K=1:4 statement here identifies the current publication plotting
entry point, not proof that those figures have been integrated into every draft.

## Plotting organization

Use `script/simulatio_script_plot/generate_publication_plots.R`. All required
plotting sources are in that folder; raw input is now `simulation_results/` and
output is `plot/sim_plot/`. See its [README](script/simulatio_script_plot/README.md)
for commands and input overrides. The old plotting sources and entry points
remain intact. No simulation result directory was created or relocated by the
assistant; the user's new checkpoint folder is used in place.

Validation generated 34 PDFs and 34 PNGs in the new, ignored directory
`tmp/publication_plot_cleanup_check_2026-11-26_4b6c1d0a2c63/`, preserving all
existing figures. R parsing and Source with a changed working directory passed.
The new Figure 1 plotted data and settings match the existing publication
Figure 1 export (excluding source-path provenance), and the rendered main PNG
was inspected. The n=500/K=1:4 selection and R option restoration also passed.

After the user supplied `simulation_results/`, all 600 raw checkpoints were
independently aggregated in 16 disjoint R batches, with the preserved five-method
metric/threshold/calibration calculations. The new publication selection was
then rendered to **34 PDFs and 34 PNGs in `plot/sim_plot/`**. The summary cache
is derived from these raw files, not copied from old publication summaries.

Validation against both `publication_plots/figures/` and the earlier scratch
export passed for all 68 figure files per reference:

- All 34 PNGs have identical RGBA pixels.
- 33 PDFs have identical content after normalizing date/ID metadata.
- The main Figure 1 PDF has identical rendered pixels at 96 dpi.
- All five plotted-table comparisons pass at numeric tolerance 1e-12; the
  largest absolute difference is 9.095e-13 in calibration calculations.
- Threshold-count curves and all numeric Figure 1 data match exactly; Figure 1
  settings also match. Source paths/hashes are intentionally different.
- The selected audit is unchanged: 480 conditions, 191,734 saved datasets,
  191,698 included, 36 errors and zero duplicates.

Reports: `plot/sim_plot/data_equivalence.csv` and
`plot/sim_plot/file_equivalence.csv`. Batch logs/intermediates remain under
`tmp/publication_parallel_20261126_224435_4699d2b9/`; reference figures and all raw
files remain intact. The normal entry point successfully reused the new cache.

## Candidates for a later cleanup — nothing removed

| Path/group | Assessment |
|---|---|
| `archive/.../simulation results/slide_prior_v1/` | Keep: raw provenance and summaries for the current publication inputs, about 31.65 GiB |
| `publication_plots/input_data/` | Keep: preserved reference summaries for validating the rebuilt plots |
| New `script/simulatio_script_plot/` | Keep: preferred publication plotting sources |
| Archived `simulation results/chunks/` | Older two-method benchmark, about 4.25 GiB; still relevant to the neighboring manuscript's older text, so retain pending manuscript reconciliation |
| `script/sim/jobs/` (220 numbered jobs), `job/run_simulation` | Legacy two-method launch path; candidate to retire from the active layout after confirming no RCC jobs need it; it sources the now-changed workhorse, so is not a frozen reproducer |
| `publication_plots/script/sim/` and old entry point | Retained original publication code; can later be consolidated with the new folder after downstream callers are updated |
| `script/sim/` and `jobs_slide/`; current slide launchers | Current n=250 pipeline; keep until a decision is made about this benchmark |
| Additive initialization, coding-mixture and lead-PIP scripts | Separate experiments and older manuscript analyses; not required by the current publication entry point, but not established as disposable |
| `job/*.out`, `job/*.err`, other logs | Later local archiving/version-control cleanup candidates; retain job provenance and error evidence first |
| `tmp/` and `output/` | Now untracked and ignored, with all existing local files retained; they include authored scripts and manuscript stages as well as caches |
| `script/scan_tissue_attempt/`, EM/initialization folders, `results*` | Separate real-data workflows, with shared simulation dependencies; folder names such as `attempt` do not establish obsolescence |

The full archived simulation result collection is still 1,061 files and about
35.90 GiB. Much of it is ignored and is not backed up by a GitHub push. Keep an
independent copy before any later data cleanup. See `SIMULATION_ROLLBACK.md`.

## Git storage and ignore rules

At inspection, Git had four packs totaling 5.94 GiB, 34.37 MiB of loose objects,
and a 12.71 MiB index. Existing reachable blob storage, grouped by one historical
path per object, is approximately:

| Historical group | Stored blob size |
|---|---:|
| `simulation results/` | 3,956.86 MiB |
| `plot/` | 1,005.30 MiB |
| `tmp/` | 406.58 MiB |
| `results_em/` | 308.63 MiB |
| `output/` | 35.62 MiB |

These are estimates from `git cat-file` stored object sizes, not guaranteed
space savings; shared objects and delta representation affect attribution.
The local branch `codex/backup-before-push-cleanup-20260914` retains 2,631 objects
not reachable from `main`, including approximately **3.92 GiB of blobs**.
It was not present among the local `origin/*` remote-tracking refs. No remote
fetch was performed. Normal garbage collection preserves reachable objects, so
it cannot discard this branch's history. [Git gc documentation](https://git-scm.com/docs/git-gc)

A later space-saving approach is to preserve this entire checkout/backup on
independent storage and use a separate single-branch clone of `main`. For a
local source, `--no-local --single-branch --branch main --no-tags` avoids copying
all local object packs and unrelated refs. This can make the active checkout's
Git directory substantially smaller without rewriting main. It does not save
total disk space while both full copies stay on the same drive, and a clone
does not carry uncommitted or ignored files. No clone or migration was performed.
[Git clone documentation](https://git-scm.com/docs/git-clone)

The root `/tmp/` and `/output/` rules prevent ordinary addition of new files
there. HEAD still contains **60,295 tmp entries (906.78 MiB)** and **2,630 output
entries (122.65 MiB)** until a future commit, but `git rm -r --cached -- tmp output`
has now removed all of them from the index while retaining local files. No
commit or push was made. Previous commits still retain their contents; this
does not shrink the existing Git history. [Git ignore documentation](https://git-scm.com/docs/gitignore)

`/simulation_results/` and `/plot/sim_plot/summary_cache/` are also ignored so
the raw checkpoints and derived intermediate data stay local.

The distinct `outputs/` and `temp/` directories were not included in the new
ignore rules. No branch deletion, reflog expiry, pruning, history rewrite or
force-push was performed.
