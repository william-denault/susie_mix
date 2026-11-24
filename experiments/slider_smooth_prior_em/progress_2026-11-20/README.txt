Read-only progress report for results_slide_prior_smooth_em_2026-11-19.
Run check_minibatch_progress.R in RStudio where the RCC result folder is
accessible. Requires jsonlite and ggplot2. No changes to installed workflow
code, no Slurm actions and no output files written by the progress script.

The final block sets root and runs progress <- check_minibatch_progress(root).
Refresh with the same call. For counts only use make_plots=FALSE.
RStudio's Plots history arrows navigate four plots when updates exist:
- per-tissue L1 change between consecutive priors;
- mean change across tissues;
- SD of change across tissues (not variance);
- all prior trajectories, dashed black initial and solid black latest.
The first update of each pass is starred in the mean/SD plots.

The report counts completed/gene_*.json receipts. results/gene_*.rds files
may be partial checkpoints; they are counted separately, not treated as
finished or running jobs. Running/pending worker counts and batch progress
come from heartbeat.json, with its timestamp and age displayed. These are
saved controller counts, not a live Slurm query. Controllers are excluded.
Missing preflight/heartbeat/history are handled during preparation.

The root prior_history.csv includes the initial prior (stage 0) and each
committed update across four passes. Current prior_role values are initial
and updated; old phase/update_method columns are not used. Changes include
the transition from the last prior of one pass to the first update of the
next. Global update numbers are retained. Before any update, only the
starting-prior plot is shown; fits can be running meanwhile.

Fixed rho=0.8 and changing minibatches mean update sizes can fluctuate.
Small steps alone do not establish convergence. Counts can refresh slightly
earlier/later than the history because separate files are published atomically.

Local test_progress.R passed on missing-history, initial-only, one-update
and cross-pass fixtures. Checks covered completion/checkpoint distinction,
temporary-file exclusion, exact L1 differences, mean/SD summaries, unchanged
input hashes and plot construction/rendering. RCC data were not read locally.
