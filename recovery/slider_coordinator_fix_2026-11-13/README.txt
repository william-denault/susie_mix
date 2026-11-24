Follow existing repair 50156272 and continue reviewed cleanup
===========================================================

The plotting-file restoration succeeded. Repair 50156272 was acknowledged
by Slurm. The full-repair coordinator stopped because sacct returned the
name "allocation" while the repair was pending. That message alone is not
evidence that the repair itself failed.

This update changes only the HOME full-repair coordinator and its checksum
entry. It does not resubmit, cancel or alter repair 50156272, and does not
change any SQUAREM code, gene results, settings or scientific checkpoints.

Upload slider_coordinator_fix_rcc_2026-11-13.zip to /home/wdenault, then:

cd /home/wdenault &&
unzip slider_coordinator_fix_rcc_2026-11-13.zip &&
cd slider_coordinator_fix_2026-11-13 &&
sha256sum -c SHA256SUMS &&
bash start.sh

Keep all existing recovery folders and their state/ receipts. Do not rerun
either plot-restoration launcher: that step has already succeeded.

The installer checks every original full-repair bundle file, preserves the
original coordinator and manifest, and acquires its startup/coordinator
locks before replacing it. The expected repair receipt must still identify
50156272. It then starts the existing detached coordinator in its original
directory, following the already-submitted repair even if it has finished.

Job tracking now:
- Checks the live job's exact ID, submission script and arguments, and
  working directory using squeue. The displayed name is not the identity.
- Preserves verified live identities and uses the existing positive sbatch
  acknowledgement if the job finished before monitoring began.
- Waits for terminal accounting. COMPLETED 0:0 is still required, followed
  by the repair's installation and continuation certificates.
- Does not treat an unverified "allocation" row as proof of completion.
  Missing/incomplete accounting or transient read failures wait and retry.
- Stops on genuine failed/timeout/cancelled jobs, incompatible commands,
  invalid receipts or the existing 48-hour waiting limit.
- Applies the same tracking to cleanup. New cleanup submissions explicitly
  set the job name. Existing cleanup receipts prevent duplicate submission.

The job name may be affected by submission options/environment; the pasted
output does not establish why this job was named "allocation". Slurm's
official reference documents that submission environment overrides #SBATCH
options, and explicit command-line options override the environment:
https://slurm.schedmd.com/sbatch.html#SECTION_INPUT-ENVIRONMENT-VARIABLES
Live queue fields: https://slurm.schedmd.com/squeue.html
Accounting records: https://slurm.schedmd.com/sacct.html

The existing plan is unchanged: archive, verify and remove the 2,663,744
selected old-slider files, retain all directories and prior history, and
exclude iterations 023 and later. SuSiE/SuSiE-mix/simulation results remain
outside the cleanup scope. Cleanup starts only after repair succeeds.

Check progress:
bash /home/wdenault/slider_full_repair_2026-11-13/status.sh

Repair logs remain at:
/home/wdenault/slider_2tissue_quota_monitor_2026-11-13/logs/repair_50156272.out
/home/wdenault/slider_2tissue_quota_monitor_2026-11-13/logs/repair_50156272.err

Old coordinator errors are archived under its previous_errors/ directory.
The analysis ERROR.json is not touched by this update.

You can close the terminal once detached startup is acknowledged. The
coordinator and quota reporter are login-node processes; a host reboot can
still stop them. Use the normal full-repair start command to resume tracking
saved receipts, not a new repair submission.

38 local tests passed; RCC calls and process launches are simulated. The
new coordinator has not been run on RCC by this local validation.
