Full two-tissue SQUAREM repair and reviewed old-slider cleanup, 2026-11-13.

RUN FROM THE RCC LOGIN TERMINAL
Upload slider_full_repair_rcc_2026-11-13.zip to /home/wdenault, then:
cd /home/wdenault
unzip slider_full_repair_rcc_2026-11-13.zip
cd slider_full_repair_2026-11-13
sha256sum -c SHA256SUMS
bash start_full_repair.sh

This command starts a detached login-node coordinator. Its PID is not a Slurm
job ID. It arranges the full sequence without requiring manual cleanup launch:

1. Install the included, unchanged quota-monitor recovery bundle into
   /home/wdenault/slider_2tissue_quota_monitor_2026-11-13. If identical files
   already exist, reuse them, including logs and repair submission receipts.
   A different installed version stops installation before overwriting files.
2. Start/reuse the detached quota reporter on the login node. It updates one
   shared HOME report every five minutes. Compute jobs read the report and
   defer new fitting if it fails or is older than 15 minutes.
3. Submit the checked recovery for failed repair 50152972, or follow the
   monitor bundle's repair job if it is already submitted. Keep both older
   recovery bundles in HOME. Frozen inputs, saved fits, warm starts, retries
   and code checksums are audited; the four-arm SQUAREM workflow resumes.
4. Wait for the repair's COMPLETED 0:0 accounting record and installation/
   continuation certificates. No cleanup job is queued during repair, because
   the repair requires the workflow to be idle while it installs code.
5. Submit cleanup apply using the existing plan from job 50152381. No new
   inventory is run. Wait for successful accounting and the verified archive
   completion certificate. SQUAREM runs independently alongside cleanup.

CLEANUP SCOPE
This launcher accepts only the existing plan with 2,663,744 selected files,
checkpoint 196, all directories retained, and iterations 023 and later
protected. Its fingerprint is recorded and must stay unchanged. The original
cleanup engine also verifies its manifest, restart dependencies and retained
metadata before deleting anything.

Selected files are old slider files in iterations 000--022 and the already
registered old workflow worker logs/locks in the plan. Archives are written
under:
/project2/mstephens/wdenault/susie_mix_archives/slider_cleanup_000_022_2026-11-13

Each archive is read back and checksum-verified before its selected loose
copies are unlinked. All directories, prior histories, protected metadata and
restart dependencies remain. Iterations 023, 024, 025 and later are excluded.
SuSiE results, SuSiE-mix results and simulation results are outside the scope.
The original 27-tissue EM remains paused. No SQUAREM model, batch, rho, tissue,
gene-selection or prior-update code is changed by this full coordinator.

The quota-monitor recovery remains byte-identical to the previously supplied
monitor bundle. It grants only one reviewed additional attempt to unfinished
quota-affected genes. Valid saved fits/receipts are reused, not rerun. Other
errors stop recovery. The total user budget remains 300 Slurm jobs; cleanup
uses one of those slots. The launcher waits if all slots are occupied.

PROGRESS
cd /home/wdenault/slider_full_repair_2026-11-13
bash status.sh
tail -n 60 full_repair.log

Detailed logs remain at:
/home/wdenault/slider_2tissue_quota_monitor_2026-11-13/logs/repair_JOBID.out
/home/wdenault/slider_2tissue_quota_monitor_2026-11-13/logs/repair_JOBID.err
/home/wdenault/slider_cleanup_000_022_2026-11-13/logs/apply_JOBID.out
/home/wdenault/slider_cleanup_000_022_2026-11-13/logs/apply_JOBID.err

SQUAREM progress:
bash /project2/mstephens/wdenault/susie_mix_2tissue/code/status.sh

DONE.json in this full-repair directory certifies that recovery was submitted
and the reviewed cleanup completed. It does not mean the SQUAREM experiments
have converged or finished; those continue under their existing schedule.

RESTARTS AND FAILURES
You can close the terminal after the coordinator acknowledges startup. Both
coordinator and reporter are detached; a login-node reboot can still end them.
Rerunning start_full_repair.sh follows saved receipts and never blindly repeats
a repair or cleanup submission. It can adopt one exact, already queued cleanup
apply job. A failed repair blocks cleanup. An ambiguous submission leaves a
pending marker and stops for inspection; preserve that marker and its logs.

The coordinator waits up to 48 hours for each submitted Slurm job and up to
24 hours for a cleanup submission slot. It never cancels jobs. A cleanup
failure/timeout is reported and not silently resubmitted; the original cleanup
journal supports a reviewed apply restart without repacking completed groups.

After the full coordinator finishes, the quota reporter continues until the
two-tissue workflow has COMPLETE.json. If the reporter later stops, restart
only that lightweight monitor with:
python3 /home/wdenault/slider_2tissue_quota_monitor_2026-11-13/quota_report.py start

Live monitor reports can still reflect RCC's underlying reporting delay and
other group users' allocations. Low/stale quota defers new work; it is not a
guarantee against another user rapidly consuming the remaining group quota.

The payload includes the detailed recovery README and validation reports.
Local tests mock Slurm, quota and process/locking behavior; this computer did
not execute the recovery or cleanup on RCC.
