Resume two-tissue SQUAREM with quota polling on the RCC login node.

CAUSE
RCC's /project2/rcc/rupat/bin/quota.py works on the login node, but returned an
empty report with exit status zero in repair job 50152972. Its source silently
exits when gateway.query returns an error, unless verbose=yes is requested.
The compute node therefore did not supply a quota table to parse. No model,
checkpoint or installed fitting code was changed by that failed repair.

RUN FROM AN RCC LOGIN TERMINAL
Upload slider_2tissue_quota_monitor_rcc_2026-11-13.zip to /home/wdenault:
cd /home/wdenault
unzip slider_2tissue_quota_monitor_rcc_2026-11-13.zip
cd slider_2tissue_quota_monitor_2026-11-13
sha256sum -c SHA256SUMS
bash start_repair.sh

The launcher starts a lightweight detached quota monitor on the login node.
It requests the RCC quota table every five minutes and atomically replaces one
small live_quota.json report in this HOME bundle directory. It occupies no
Slurm slot. A shared lock prevents duplicate monitors. Startup must receive
acknowledgement from the newly launched process before proceeding.

The repair launcher verifies the original receipt/accounting for failed job
50152972 (FAILED 1:0), reads a fresh valid quota report, confirms planning job
50152381 completed, and submits one replacement repair. The completed cleanup
inventory is reused; it is not recomputed. Keep both older recovery bundles and
their logs in place. Positive or ambiguous submission receipts block duplicate
repair submission; never delete a marker to force a new submission.

The repair checks fresh quota before its audit and again before installation.
Compute controllers never call the quota service: they read the same HOME
report. A missing, malformed, stale (15 minutes), failed or inconsistent report
blocks new fitting work. Failed monitor queries replace previous successes.
The underlying error/report is preserved, including a zero-exit empty response.

You can close your terminal after startup/submission: the monitor has its own
session with redirected stdin/stdout/stderr. A login-node reboot or process
termination still stops it. The controller then defers new fitting when the
report expires; restart ONLY the monitor (no new repair job) with:
python3 /home/wdenault/slider_2tissue_quota_monitor_2026-11-13/quota_report.py start

Monitor health:
python3 /home/wdenault/slider_2tissue_quota_monitor_2026-11-13/quota_report.py check
tail -n 15 /home/wdenault/slider_2tissue_quota_monitor_2026-11-13/quota_monitor.log
The monitor exits when the two-tissue workflow publishes COMPLETE.json.

PRESERVED RECOVERY AND CLEANUP
The audit verifies frozen evaluation inputs, current job registrations, saved
outputs and warm starts. Unfinished genes with exhausted quota-related attempts
receive one additional attempt, bound to that input. Valid saved fits and
receipts are reused; no gene is skipped. Other explicit errors block repair.
Six passes x 61 batches per arm, damping, priors and fitting mathematics remain
unchanged. Backups/audit use susie_mix_2tissue/repairs/quota_resume_2026-11-13/.

The original cleanup bundle receives the already reviewed queue exception for
independent two-tissue jobs with exact names, job scripts and working directory.
The original 27-tissue EM remains paused. All directories and iterations 023
and later remain protected, along with histories and restart dependencies.
No SuSiE/mix result files are changed. This bundle does not apply cleanup.

Restart requires 100,000 entries of soft and 200,000 of hard file headroom.
Controllers defer new work below 50,000 soft or 100,000 hard headroom. Existing
workers may finish; the reserved successor checks again later. The report is
polled every five minutes, but RCC's underlying report can lag 15 minutes.
This reserve cannot prevent other group users suddenly consuming quota.
The all-user budget stays 300 jobs, with an upper limit of 298 fitting workers.

CHECK REPAIR
cat /home/wdenault/slider_2tissue_quota_monitor_2026-11-13/repair_submission.json
tail -n 60 /home/wdenault/slider_2tissue_quota_monitor_2026-11-13/logs/repair_*.out
tail -n 60 /home/wdenault/slider_2tissue_quota_monitor_2026-11-13/logs/repair_*.err
bash /project2/mstephens/wdenault/susie_mix_2tissue/code/status.sh

After the repair submits a SQUAREM controller and completes 0:0, the already
planned cleanup can be applied separately (no new plan):
cd /home/wdenault/slider_cleanup_000_022_2026-11-13
sha256sum -c SHA256SUMS
bash start.sh apply
Do not apply cleanup concurrently with repair installation. After successful
installation, the updated guard permits independent SQUAREM jobs alongside it.

RCC quota reference: https://docs.rcc.uchicago.edu/storage/main/
Slurm job identity fields: https://slurm.schedmd.com/squeue.html
