32 GiB worker requests for the running informed-prior online EM
=============================================================

User-provided completed cold-fit MaxRSS peaks were 18,048--18,724 MiB.
32 GiB (32,768 MiB) leaves about 75% headroom above the largest reported peak.
This is evidence from completed jobs, not an upper bound for every gene.
First attempts request 32 GiB; arrays containing retries request 48 GiB.
Controllers continue to request 16 GiB. One CPU per worker is retained.

Upload slider_prior_informed_memory32_rcc_2026-11-17.zip, then:
  cd /home/wdenault
  unzip slider_prior_informed_memory32_rcc_2026-11-17.zip
  cd slider_prior_informed_memory32_2026-11-17
  bash start.sh

This is a resource-only adapter for the already installed online-zero V1/V2
runtime (their runtime manifests are identical). It does not restart the EM,
archive results again, change the batch plan, alter priors/rho, or edit the
frozen runtime/configuration/model. Existing gene fits keep running with their
existing memory allocations; no worker job is cancelled or requeued.

The installer stops only this workflow's reserved/controller jobs, waits for
Slurm to confirm their exit, and launches a replacement resident controller
using the same verified online engine and atomic checkpoint recovery. The replacement
keeps the 60-second polling and the current batch/checkpoint. An alternative
controller entry point supplies explicit --mem arguments to the unchanged
worker script. Successor controllers use the same resource adapter, so the
policy persists across the 22-hour controller rotations.

Currently pending first-attempt workers are briefly held in groups of at most
40, changed to MinMemoryNode=32768, and released. Jobs already held by the user
or administrator are skipped. Jobs that start during the hold request are not
resized, suspended or cancelled; their temporary hold flag is released. Only
expanded task IDs registered to this exact workflow may be changed. The other
held EM is untouched. Completed files and scientific inputs are left intact.

If the cluster denies pending-job memory changes, temporary holds are released
and the new controller still starts with 32 GiB for future first attempts. The
partial update is printed and recorded. A failure to release a temporary hold
stops installation with its recovery journal retained; rerun this start.sh.
Ambiguous submissions and unresolved workflow errors are never silently cleared.

The 48 GiB fallback applies to any retried gene, including an OOM failure,
within the existing maximum of three attempts. An array containing both new
and retried genes uses 48 GiB for the whole array. This avoids lowering a retry
request back to 32 GiB. No extra fitting attempts are granted.

The adapter and journals live under:
  workflows/slider_prior_informed_em/resource_controls/memory32_2026-11-17/
  workflows/slider_prior_informed_em/repairs/memory32_2026-11-17/

Status:
  bash /home/wdenault/slider_prior_informed_memory32_2026-11-17/status.sh

Rerunning start.sh is safe: it recovers its temporary holds, and does not
restart a controller already using this adapter. Use this start.sh for future
controller restarts; using the older online-zero resume.sh after all jobs have
ended would launch the original controller with its original 48 GiB policy.

Reduced requests can improve placement but cannot guarantee 298 running jobs.
Slurm resource availability, priority and QoS limits still apply. Strict batch
boundaries are unchanged: all ~300 genes finish before the next prior update.

Slurm references:
https://slurm.schedmd.com/scontrol.html (hold/release; MinMemoryNode; array task IDs)
https://slurm.schedmd.com/sbatch.html (command-line memory overrides script directives)
