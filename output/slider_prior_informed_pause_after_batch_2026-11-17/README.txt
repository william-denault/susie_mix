Finish the current Midway2 minibatch, checkpoint, then pause
=========================================================

Run on a Midway2 login node, not Midway3:
  cd /home/wdenault &&
  unzip slider_prior_informed_pause_after_batch_rcc_2026-11-17.zip &&
  cd slider_prior_informed_pause_after_batch_2026-11-17 &&
  bash start.sh

This is a one-time pause of results_slide_prior_informed_em. The active batch
is selected when the controller handoff completes, and its iteration/batch
and stage are printed. If the preceding batch just completed and no next
batch was prepared, the run pauses at that existing boundary immediately.

The adapter replaces only the registered informed-EM controller and its
reserved successor. It does not cancel, suspend, hold or requeue any gene job.
Pending and running workers finish normally. Missing/failed genes in the
selected batch keep the existing retry policy; no incomplete batch is skipped.
The controller still polls every 60 seconds and submits only work needed to
finish the selected minibatch. pi-dfreedman, 24G first attempts, 48G retries,
16G controllers, rho=0.8 and all frozen scientific code/settings are preserved.

After the original commit and history functions save that batch's prior update,
the controller writes PAUSED.json and exits BEFORE the immediate next-batch
loop. Its reserved successor uses the same adapter, observes the saved pause
and exits without queuing another successor or any genes. This may briefly
leave one controller pending/running after PAUSED first appears.

Check from the bundle directory on Midway2:
  bash status.sh
Wait for PAUSED. DRAINING means the selected batch is still finishing.
ERROR.json means an actual error requiring investigation; it is never cleared
or interpreted as a successful pause. Worker failure limits remain unchanged.
If installation is interrupted, rerunning start.sh resumes the same pause
request without extending its target or duplicating its controller.

To resume after PAUSED, from this bundle directory on Midway2:
  bash resume.sh
This calls the already installed original pi-dfreedman adapter to continue
from the same saved prior/checkpoint. It does not restart finished genes.
This pause request is one-time; start.sh refuses to rearm it after resume.

Files under the existing workflow:
  resource_controls/pause_after_batch_2026-11-17/  (new controller adapter)
  repairs/pause_after_batch_2026-11-17/           (request and pause journal)
No previous bundle/adapter is overwritten. No other EM or the Midway3 smoke
jobs are targeted. Shared files do not imply a shared Slurm queue; the host
check requires Midway2 for each command.

Only the registered controller IDs are cancelled during replacement; no
Slurm array IDs are passed to scancel. Slurm reference:
https://slurm.schedmd.com/scancel.html
