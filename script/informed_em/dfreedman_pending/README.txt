Move pending informed-prior EM workers to pi-dfreedman
====================================================

Upload slider_prior_informed_dfreedman_pending_rcc_2026-11-17.zip, then:
  cd /home/wdenault &&
  unzip slider_prior_informed_dfreedman_pending_rcc_2026-11-17.zip &&
  cd slider_prior_informed_dfreedman_pending_2026-11-17 &&
  bash start.sh

The 16G jobs are the resident controller and its queued successor. The
controller manages the queue and commits prior updates. Gene workers retain
24G for first attempts and 48G for retries. This patch changes only the billing
account of eligible existing pending workers; the installed Freedman adapter
already handles future submissions. The current controller is not replaced.

The patch verifies the installed dfreedman_2026-11-17 adapter, its frozen
scientific runtime and inputs. It selects this workflow's registered,
expanded array task IDs that are PENDING under pi-mstephens, excluding
pre-existing user/admin holds. It does not use an array parent ID to update
jobs: that could affect running tasks as well.

In groups of at most 40, it rechecks eligibility, journals and temporarily
holds the pending tasks, checks that they are still pending, updates
Account=pi-dfreedman, confirms the account and unchanged memory, then releases
its temporary holds. Tasks that have started meanwhile retain their account
and memory; a hold on a running task does not suspend or cancel it, and this
patch clears its own transient hold flag. Running tasks are never cancelled,
suspended, requeued or resubmitted. Job IDs and task receipts stay unchanged.

Both 24G first attempts and 48G retries are included. The unrelated held
slide_online job, pre-existing holds, controllers and other workflows are
excluded. No new Slurm jobs are submitted. Saved gene results, scientific
code/configuration, progress, priors, rho=0.8 and batch plan are not rewritten.
The active controller can keep polling throughout the patch.

The last supplied status had 1/610 stages committed and batch 2 at 57/300
receipt files: the first minibatch was complete. This patch resumes the same
run; it does not restart that minibatch or any fits.

Repeat start.sh if interrupted. It first recovers any temporary holds recorded
by this patch, then skips jobs already moved to Freedman. For cleanup alone:
  bash start.sh --release-only
An account update denied by Slurm produces an error and releases temporary
holds; it does not cancel/resubmit jobs. Some tasks may have changed before a
partial failure; the journal records confirmed updates and rerunning is safe.
If a scheduler outage prevents releasing holds, rerun the command when Slurm
is reachable. Avoid manually changing the same tasks while the patch runs.

Journal:
  /project2/mstephens/wdenault/susie_mix/workflows/slider_prior_informed_em/repairs/dfreedman_pending_2026-11-17/

Check progress, accounts and memory with the already installed status command:
  bash /home/wdenault/slider_prior_informed_dfreedman_2026-11-17/status.sh

Individual task accounts:
  squeue -r -u "$USER" -o "%.20i %.32j %.16a %.10T %.8m"

Running older jobs can still show pi-mstephens, as can the unrelated held job.
Pending tasks moved by this patch and future new submissions use pi-dfreedman.
This changes compute billing; the existing per-user scheduling limits remain
in effect. It does not guarantee a faster start or move any result files.

Slurm account updates, expanded array IDs and hold/release semantics:
https://slurm.schedmd.com/scontrol.html
