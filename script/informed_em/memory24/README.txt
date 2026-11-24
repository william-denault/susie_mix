24 GiB worker requests for the running informed-prior online EM
=============================================================

Upload slider_prior_informed_memory24_rcc_2026-11-17.zip, then:
  cd /home/wdenault &&
  unzip slider_prior_informed_memory24_rcc_2026-11-17.zip &&
  cd slider_prior_informed_memory24_2026-11-17 &&
  bash start.sh

This upgrades the installed memory32_2026-11-17 adapter. Both the unchanged
online-zero runtime and the deployed memory32 adapter are checksum-verified
before any scheduler changes. The previous bundle and adapter are preserved.

Policy:
- First attempts: 24 GiB (24576 MiB).
- Retries: 48 GiB (49152 MiB), within the existing maximum of three attempts.
- Controllers: 16 GiB. Workers retain one CPU each.
- An array containing any retried gene requests 48 GiB for the whole array.

Existing RUNNING gene jobs keep their current 32/48 GiB allocations. No worker
job is cancelled, suspended or requeued. Completed results, receipts, priors,
state, progress, batch order, rho=0.8 and the scientific runtime are preserved.
The same results directory is used:
  /project2/mstephens/wdenault/susie_mix/results_slide_prior_informed_em

The installer replaces only this workflow's controller and reserved successor.
It verifies their registered IDs, cancels the successor first, then the resident
controller, and waits for their exit before taking the controller lock. Gene
jobs continue independently. The replacement resumes the existing batch and
uses the unchanged engine's atomic checkpoint/commit recovery. It polls every
60 seconds and keeps the same worker queue budget. Its future successors use
the new adapter, preserving the 24/48 GiB policy across controller rotations.

Pending first-attempt workers above 24 GiB are briefly held in groups of at most
40, changed to MinMemoryNode=24576, then released. Existing user/admin holds and
pending retries are skipped. Workers that start during the hold request retain
their allocations; only the temporary hold flag is cleared. Only expanded task
IDs registered to this exact informed workflow are eligible. The other held EM
and unrelated jobs are untouched.

If Slurm denies a pending-memory change, our temporary holds are released and
the replacement still uses 24 GiB for future first attempts. This partial result
is printed and recorded; existing requests may remain at their old size. If a
hold cannot be released or installation is interrupted, rerun this start.sh to
recover its journal. Unresolved workflow errors or ambiguous sbatch responses
are preserved for inspection rather than silently cleared or resubmitted.

Rerunning start.sh with an active controller already using this adapter performs
no duplicate restart. With no active controller it resumes the same run. Use
THIS start.sh for future restarts; older launchers can restore older policies.

Status:
  bash /home/wdenault/slider_prior_informed_memory24_2026-11-17/status.sh

The new controller initially may be PENDING with BeginTime or Resources; the
heartbeat shows its new ID after it starts and completes a controller check.
Running workers continue while the replacement waits for an allocation.

Adapter and installation journal:
  workflows/slider_prior_informed_em/resource_controls/memory24_2026-11-17/
  workflows/slider_prior_informed_em/repairs/memory24_2026-11-17/ACTIVE.json

The largest supplied completed-worker MaxRSS was 18724.29 MiB (18.285 GiB).
24 GiB leaves 5851.71 MiB, about 31%, above that observed peak. Remaining genes
may require more, hence the 48 GiB retry fallback. Reduced requests may improve
placement but cannot guarantee 298 running workers. Strict minibatch boundaries
remain: all 299/300 genes finish before the next prior update; 61 updates/scan.

Slurm references:
https://slurm.schedmd.com/scontrol.html
https://slurm.schedmd.com/sbatch.html
