Midway3 caslake smoke test for the informed-prior EM
==================================================

This is an isolated compatibility/replay test, not a migration or new EM run.
It reads the active frozen model, completed first-minibatch fits and GTEx data
under /project2. RCC cross-mounts project2 on Midway2 and Midway3; no GTEx copy
is needed. Home directories and installed software are cluster-specific.

Upload the ZIP to your MIDWAY3 home, then log in to Midway3:
  ssh wdenault@midway3.rcc.uchicago.edu
  cd /home/wdenault &&
  unzip slider_prior_informed_midway3_smoke_rcc_2026-11-17.zip &&
  cd slider_prior_informed_midway3_smoke_2026-11-17 &&
  bash start.sh

The launcher rejects a Midway2 host. It verifies bundle checksums and the
installed online-zero-v2 runtime/frozen inputs, snapshots model.rds and tests
the Slurm request before submitting one setup job:
  partition caslake; account pi-dfreedman; one CPU; 16G; one-hour limit.

Setup loads R/4.2.0, tests the exact four frozen package versions, records
sessionInfo and package paths, checks shared GTEx inputs, runs PLINK --version,
and validates small synthetic cold/warm slider fits. It then selects three
completed, nonexcluded genes from the first minibatch, spanning small, median
and large saved-result sizes. This is a deterministic compatibility sample,
not a representative benchmark of all 18,263 genes.

Only after setup passes, it submits three independent full-gene jobs:
  partition caslake; account pi-dfreedman; one CPU each; 24G each;
  at most three concurrent tasks; six-hour time limit per task.

Each gene is genuinely refitted from a cold start, using all its frozen
tissues, the original 52%/3% prior, fixed 17-point grid, L=10, tol=1e-5,
max_iter=5000 and the unchanged deployed worker functions. No saved fit is
used as its starting point. The benchmark validates convergence and posterior
counts and compares the result against a copied Midway2 reference. It does
not perform any EM update or write to the active project/run.

Outputs and logs:
  /scratch/midway3/wdenault/slider_prior_informed_midway3_smoke_2026-11-17_baseline/

Check from the bundle directory on Midway3:
  bash status.sh

The report includes elapsed time and Slurm TotalCPU/MaxRSS (.batch rows).
OVERALL PASS requires all three validated replays and per-tissue differences
at most 1e-4 in PIP, 1e-4 in 17-point posterior counts, and 1e-3 in final ELBO.
REVIEW means numerical agreement needs inspection before migration; it does
not silently accept a changed scientific result. A few genes cannot establish
whole-run speedup, 24G sufficiency for every gene, or 298-job concurrency.

The current Midway2 controller, running/pending workers, priors, results,
receipts and batch progress are never modified. The smoke test submits no
controller and never invokes the production commit or initialization code.

Package/environment diagnostics:
  packages.csv, sessionInfo.txt, data_access.csv, plink_version.txt
  logs/setup_*.out and logs/setup_*.err
  genes.csv, genes/<gene>/comparison.csv, summary_1.csv ... summary_3.csv

Existing libraries are read only. The loader checks the shared run's r_library
and the Midway3 R environment. It does not install or replace packages. If a
frozen package is missing/incompatible, setup stops before any real gene task
is submitted, with the expected version and load error in packages.csv. Share
that report so a separate Midway3 library can be prepared without touching the
active Midway2 environment. If a suitable additional Midway3 library already
exists, SMOKE_R_LIBS can point to it before launching a new test label.

Rerunning start.sh with the same label does not duplicate jobs. After fixing
an environment issue, use a fresh label (status must use the same label):
  bash start.sh --label environment2
  bash status.sh --label environment2

Optional alternative R module (versions are still checked):
  bash start.sh --label r421 --r-module R/4.2.1

If an original gene task fails specifically with OUT_OF_MEMORY, wait until
all three original tasks finish, then request a single 48G retry round:
  bash retry_oom.sh
Only those confirmed OOM task indices are retried, at most once. Completed
fits are skipped. Other errors/timeouts are reported for inspection. No
automatic retry loop or cancellation of other work is performed.

An unresolved sbatch acknowledgement remains journaled and is not replayed.
Inspect Slurm before removing or changing any such marker.

RCC references:
https://docs.rcc.uchicago.edu/storage/main/
https://docs.rcc.uchicago.edu/software/apps-and-envs/r/
https://docs.rcc.uchicago.edu/slurm/partitions/
