Restore the protected plotting helper and continue full repair (v2)
=================================================================

The quota check in repair 50153294 passed. That repair stopped at the
protected-code check for code/plot_convergence.R, before the scientific
checkpoint audit and before any cleanup. This bundle addresses that exact
failure. It reuses the already installed quota-monitor and full-repair bundles.

Version 1 unnecessarily required an exact sentence in the old error log.
Version 2 preserves that log for diagnosis and bases restoration on direct
verification of the installed runtime files. Every other protected file must
still match its reviewed SHA256. The exact failed job identity, idle workflow,
quota headroom, checkpoint and submission guards remain enforced.

Upload slider_plot_restore_v2_rcc_2026-11-13.zip to /home/wdenault, then run
these commands in the RCC login terminal:

cd /home/wdenault &&
unzip slider_plot_restore_v2_rcc_2026-11-13.zip &&
cd slider_plot_restore_v2_2026-11-13 &&
sha256sum -c SHA256SUMS &&
bash start.sh

Keep the original /home/wdenault/slider_plot_restore_2026-11-13 directory.
Both launchers share its lock and state/ receipts so installing v2 cannot
lose a pending submission or duplicate a positively acknowledged repair.
The original launcher's source and checksums are not overwritten.

What it does
------------
1. Verifies the full-repair bundle, the exact failed repair in Slurm accounting,
   the absence of active jobs, and a fresh report from the login-node quota
   monitor. Preserves the historical log, if present, without depending on its
   wording. Every other runtime file must match the reviewed version.
2. Copies the current plotting helper, byte for byte, to an analysis/ file
   with its content hash in the name. An additional exact backup and the
   original checksum manifest are kept in the original launcher's state/.
3. Restores only the reviewed protected plot helper and its checksum entry.
   All numerical code, settings, histories, fitted results and checkpoint
   files are preserved. All protected-code checks remain enabled.
4. Submits one replacement repair. After Slurm returns a valid job ID, it
   archives the old receipt and records the new job for the existing full
   recovery coordinator. An uncertain submission is never blindly repeated.
5. Restarts the detached full-repair coordinator. The original recovery then
   audits and reuses the valid fits, repairs quota-related attempt accounting,
   installs the quota guard and resumes the two-tissue SQUAREM experiment.
   Only after that repair job succeeds does the coordinator apply the existing
   2,663,744-file archive/verify/remove plan. It does not repeat planning.

The cleanup still keeps every directory, all prior histories and restart
dependencies, and excludes iterations 023 and later. SuSiE, SuSiE-mix and
simulation results are outside its scope. The old 27-tissue EM stays paused.

Checking progress
-----------------
bash /home/wdenault/slider_full_repair_2026-11-13/status.sh

The replacement repair's logs are in:
/home/wdenault/slider_2tissue_quota_monitor_2026-11-13/logs/repair_JOBID.out
/home/wdenault/slider_2tissue_quota_monitor_2026-11-13/logs/repair_JOBID.err

The new job ID is printed by start.sh and saved in:
/home/wdenault/slider_plot_restore_2026-11-13/state/SUBMITTED.json
Historical log evidence is preserved there as repair_50153294_HASH.err,
with its actual hash and match result in repair_log_review.json.
The full coordinator's DONE.json certifies repair and cleanup completion;
it does not mean that the SQUAREM experiment has finished all its passes.

After the detached coordinator confirms it has started, the login terminal
can be closed. Do not start another manual repair or delete ERROR.json.
If start.sh reports STOP, retain its output and all state/ records.

For future plotting edits, edit the preserved analysis/ copy, not the
checksum-protected code/plot_convergence.R. The protected plot helper is a
manual plotting utility; it is not part of the numerical fitting routine.

Validation is documented in VALIDATION.txt. Local tests simulate RCC
scheduler responses; this bundle has not been run on the user's RCC account.
