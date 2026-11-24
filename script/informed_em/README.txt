Informed-start slider online EM
==============================

New results: /project2/mstephens/wdenault/susie_mix/results_slide_prior_informed_em
New runtime: /project2/mstephens/wdenault/susie_mix/workflows/slider_prior_informed_em

Initial probability: 0.52 at delta=0; 0.03 at each other point of the existing
17-point grid. This is an initialization, not a fixed mixture fraction.

Iteration 000 fits the original frozen gene/tissue cohort from cold starts at
that prior. Its counts initialize only the per-tissue total sufficient-statistic
scale. The probability shape stays exactly 52/3/.../3. No old fitted prior or
old gene posterior initializes this experiment. Existing QC exclusions, renamed
gene mapping, genotype coding, L=10, and likelihood/count calculations are kept.

Iterations 001--010 are full scans through all frozen genes, in shuffled,
balanced minibatches of at most 300 genes (61 batches for 18,263 genes). Every
batch uses rho=0.8: S_new = 0.2*S_old + 0.8*counts/batch_gene_count; priors are
the normalized S rows. Null, forced-additive and V=0 contributions are excluded
by the established count code. There is no prior floor or pseudocount.

The schedule stops after iteration 010. No learning rate after ten scans has
been chosen. This is a pilot schedule, not a convergence claim. PVE 0.40 and
100 genes are laptop simulation settings, not restrictions on the GTEx run.

Every iteration has its own folder, containing results/, batches/, priors.csv,
grid.csv, settings.rds, manifest.csv and the prior histories. Each batch has its
frozen input, manifests, running counts, updated prior, audit and commit. Root
prior_history.csv, prior_history_long.csv, online_latest_priors.csv and
iteration_summary.csv follow the existing online-EM layout. All new full gene
fits are retained; no iteration cleanup is enabled in this bundle.

Upload slider_prior_informed_em_rcc_2026-11-16.zip to /home/wdenault, then:

  cd /home/wdenault
  unzip slider_prior_informed_em_rcc_2026-11-16.zip
  cd slider_prior_informed_em_2026-11-16
  bash start.sh

The new run reads only model.rds and initial_priors.csv from the original
workflows/slider_online_015_025 to obtain immutable cohort metadata and tissue
names. It checks their hashes, records private copies, and replaces all prior
weights. It does not stop, edit, resume or clean up the previous EM. The launcher
waits for a safe queue window and can time out after ten minutes if another
slider experiment is active; retry the same command with --resume once that
work has finished. Existing valid results are reused on --resume.

Slurm workers use broadwl, R/4.2.0 and the established 298-worker/300-user-job
limits. A successor controller is queued before aggregation, and every gene
has validated, checksum-protected receipts. Ambiguous submissions stop rather
than duplicate jobs; workers have at most three attempts. Runtime/model/plan
files are checksum protected. The bundled susieR 0.16.6 source is installed in
the NEW private library only if needed; other existing dependencies must match
the old frozen versions. No shared R package is installed or changed.

Progress:
  bash status.sh
  tail -n 40 /project2/mstephens/wdenault/susie_mix/workflows/slider_prior_informed_em/logs/control_*.out

See DECISION.txt and the included pilot_results / pilot_squarem_results for the
laptop comparisons, and VALIDATION.txt for local checks and their limits.

Simulation reruns: copy simulation/ under susie_mix/script/informed_em, open
run_simulation.R and Source. Change CONFIG$output_dir to a fresh directory to
preserve existing runs. Use your installed susieRSlidePrior >= 0.3.0 library or
SLIDER_R_LIBRARY. The SQUAREM script reuses the EM pilot data and frozen anchors.
