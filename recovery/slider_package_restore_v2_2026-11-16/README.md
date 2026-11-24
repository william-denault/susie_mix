# Restore the frozen package environment and resume slider EM

Version 2 fixes the audit of a partially dispatched batch. The original repair
stopped before installing any package because it demanded a failed-worker log
even for genes the EM controller had never submitted. This version checks every
registered attempt as before, then starts the remaining genes for the first
time. Missing logs for a submitted gene still stop the repair. The old bundle,
its launch records, and its logs remain untouched.

The slider EM expects susieR 0.16.6, susieRSlidePrior 0.3.0, data.table 1.18.6.1,
and matrixStats 1.5.0. The shared susieR was replaced by 0.14.2, built November 15
at 21:15:17 UTC. Batch 43 committed; batch 44 workers then failed the package
version check before fitting. The actual fit remains susieRSlidePrior::susie.

This repair installs only susieR 0.16.6 into a PRIVATE library:
/project2/mstephens/wdenault/susie_mix/workflows/slider_online_015_025/r_library/susieR_0.16.6_R4.2
It never installs into the shared user or system R libraries. Other jobs and
their packages remain untouched. No quota check or archive cleanup is included.

Upload slider_package_restore_v2_rcc_2026-11-16.zip to /home/wdenault with WinSCP.
After it appears in the remote pane, run:

```bash
cd /home/wdenault &&
unzip slider_package_restore_v2_rcc_2026-11-16.zip &&
cd slider_package_restore_v2_2026-11-16 &&
sha256sum -c SHA256SUMS &&
bash start.sh
```

The launcher prints a repair job and an afterany recovery job. Slurm owns the
continuation after both IDs print. The terminal can close. No further manual
controller or array submission is needed.

The repair checks the complete unchanged November 10 runtime, installed 520-stage
schedule, checkpoint 197, batch-44 input and each submitted gene's actual startup
error log. It records which unfinished genes had audited package failures and
which were never in a registered task. Never-submitted genes must have no
contradictory attempt or result artifacts. Unknown failures are not excused.
The audit prints the number of genes in each group. Package source comes from the
susieR 0.16.6 tag at commit ef213feed2cb82419677661a8c986e1504df2c73; the source
tarball is included, so RCC does not need to download it. Standard R build tools
and the existing dependency packages must be available under R/4.2.0.

After installing privately, all four frozen versions, their loadability, the
private susieR path, checkpoint, gene membership and warm-start paths are checked.
Then the ORIGINAL worker scripts receive one additional attempt per audited
failed gene and a first attempt per never-submitted gene, using that environment.
Each unfinished gene is submitted at most once by this repair. Existing valid
outputs are reused.
All original failed task/submission records are preserved, and no retry counter
or scientific file is reset. Arrays respect the shared 300-job budget and the
298-worker cap. The original longest-first ordering and model settings remain.

ERROR.json stays in place while the repair workers run, preventing a competing
controller. Only after all 299 outputs validate and workers exit is that exact
error moved into the repair record and the ORIGINAL controller submitted.
It commits batch 44, finishes iteration 25, and runs 26--30 at rho=0.8, stopping
after 30. Neither the fitting code nor scheduler code is replaced. R library
settings propagate through the existing --export=ALL submission chain.

Progress:

```bash
tail -n 50 /home/wdenault/slider_package_restore_v2_2026-11-16/logs/{repair,recover}_*.{out,err}
```

During this targeted repair, the usual status command still displays the old
ERROR.json by design. Watch the repair log's batch-44 validated count. Successful
handoff prints 'Submitted EM controller ... with private susieR 0.16.6'. Then use:

```bash
bash /project2/mstephens/wdenault/susie_mix/workflows/slider_online_015_025/code/status.sh
```

The recovery job follows already registered retries and never repeats them. An
unresolved submission or a new worker failure stops for diagnosis. All records
are in workflow/repairs/package_restore_2026-11-16/. Keep this HOME bundle and
the private library for reproducibility. If a later unrelated interruption
requires an inspected manual resume, use this bundle's resume_em.sh so the
frozen package environment is restored before the normal launcher is called.
Do not rerun the earlier schedule-update or cleanup bundles.

The frozen model records package versions, not the historical susieR source
commit. The supplied tag restores the recorded release version; the actual
slider package and its recorded 8f99d4a commit are not reinstalled or changed.
