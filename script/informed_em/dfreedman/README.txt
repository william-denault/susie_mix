pi-dfreedman account for future informed-prior EM submissions
===========================================================

Upload slider_prior_informed_dfreedman_rcc_2026-11-17.zip, then:
  cd /home/wdenault &&
  unzip slider_prior_informed_dfreedman_rcc_2026-11-17.zip &&
  cd slider_prior_informed_dfreedman_2026-11-17 &&
  bash start.sh

This upgrades the already installed memory24_2026-11-17 adapter. The installer
verifies the previous adapter and the frozen online-zero scientific runtime.
It adds --account=pi-dfreedman explicitly to every NEW submission: first-attempt
workers, retries, the replacement controller and future controller successors.
The explicit option overrides an inherited/default pi-mstephens account.

Memory remains 24 GiB for first attempts, 48 GiB for retries and 16 GiB for
controllers. An array containing any retry uses 48 GiB. The existing maximum
of three attempts is unchanged; retry history is retained across this handoff.

Existing gene jobs are not changed, including any workers already pending when
the installer runs. They keep their current job IDs, account, memory request
and hold state. Running workers continue; no worker is cancelled, suspended,
held, released or requeued. Only jobs submitted after the handoff use Freedman.
A Slurm requeue of an already-submitted job keeps its original account; a new
retry submitted by our controller uses pi-dfreedman.

Before stopping the old controller, the installer uses sbatch --test-only to
validate the new controller request with pi-dfreedman. This submits NO test job.
If that dry run fails, existing jobs/controllers remain in place and the error
is printed. It does not reserve resources or guarantee when the new controller
will start. No account default, association, QoS or partition is modified.

After validation, only this workflow's registered reserved successor and
resident controller are replaced, in that order. The replacement resumes the
saved batch, uses the unchanged engine's atomic commit/checkpoint recovery, and
polls every 60 seconds. Gene jobs continue while the controller is replaced or
waiting for allocation. Its Slurm-reported account is checked on startup.

Results remain in:
  /project2/mstephens/wdenault/susie_mix/results_slide_prior_informed_em

The frozen runtime/config/model, completed fits/receipts, current state,
progress, prior, rho=0.8, gene ordering and 299/300-gene batch plan are preserved.
The plan still has 61 updates per scan and ten scans, with 610 updates in total.
No new initialization, archival move, result deletion or fitting-code edit is
performed. A batch still waits for all its genes before the next prior update.

This changes compute billing only. The results remain subject to the existing
mstephens storage/file-count quotas, and the existing per-user scheduling
limits remain in effect. It does not accelerate currently running fits.

Status:
  bash /home/wdenault/slider_prior_informed_dfreedman_2026-11-17/status.sh

Status shows progress and groups actual queued/running jobs by account, state
and memory. It is expected that older workers still show pi-mstephens while the
new controller and subsequently submitted workers show pi-dfreedman. A new
controller can initially be pending; its heartbeat updates after it starts.

Rerunning this start.sh is safe: it does not duplicate a controller already
using this adapter/account. If no controller remains, it resumes the same run.
Use THIS start.sh for future restarts. Older launchers may restore an older
account policy. Unresolved workflow errors and ambiguous submission markers
are preserved for inspection and are never silently cleared or replayed.

Adapter and installation journal:
  workflows/slider_prior_informed_em/resource_controls/dfreedman_2026-11-17/
  workflows/slider_prior_informed_em/repairs/dfreedman_2026-11-17/ACTIVE.json

Slurm account semantics and dry run:
https://slurm.schedmd.com/sbatch.html
RCC accounts and allocations:
https://docs.rcc.uchicago.edu/slurm/main/
