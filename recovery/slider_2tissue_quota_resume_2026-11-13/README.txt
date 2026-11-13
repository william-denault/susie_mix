Resume two-tissue minibatch SQUAREM after the group file quota failure.

Upload this ZIP to /home/wdenault, unzip, verify SHA256SUMS, and run:
bash start_detached.sh

The login-node launcher waits for planning job 50152381 to finish COMPLETED,
exit 0:0, with the cleanup PLAN.json present. It does not queue a dependent
Slurm job while the old planner is running: that planner prohibits other jobs.
The launcher is detached; closing the terminal does not normally terminate it.
It waits up to 24 hours. A login-node reboot can still end it; launcher.log and
repair_submission.json record progress. Do not launch the original cleanup
apply job until this repair has finished successfully.

Once the plan finishes, a repair job verifies the exact reviewed code versions,
current evaluation registrations, validated outputs and warm starts. It checks
the live quota with at least 100,000 entries of soft headroom and 200,000 of hard
headroom required for this restart. No fitted result, prior, batch order, rho,
SQUAREM formula, cohort, accepted update or history is changed.

For an unfinished gene that exhausted three or more submissions, a fixed
allowance permits ONE additional attempt bound to the current evaluation input.
Explicit quota errors qualify. A missing/empty last error log qualifies only
when the SAME evaluation has explicit disk-quota errors. Other last errors stop
the repair for inspection. All previous task records and the original ERROR
are preserved. A retry still validates its frozen input; the existing R worker
adopts a valid saved fit and recreates its summary/receipt without refitting.
Completed receipts remain authoritative. No gene is silently omitted.

The repair changes only run.py and adds the reviewed retry/quota helper and its
checksum-protected policy. The installed manifest is updated transactionally
while no experiment workers/controller are active. Backups, audit and recovery
plan are stored under susie_mix_2tissue/repairs/quota_resume_2026-11-13/.

The original cleanup bundle in /home/wdenault is updated with a narrowly scoped
queue exception for the two-tissue controller and worker job names. Both the
working directory and job script must match susie_mix_2tissue. The old 27-tissue
EM and other active jobs still block cleanup. The archive plan, protected
023--025, all directory preservation and verification-before-unlink logic are
unchanged. No old EM job is released or resumed. No cleanup is applied by this
recovery bundle; after repair succeeds, run the original `bash start.sh apply`.

The SQUAREM controller now checks file-quota headroom before starting new work.
It defers new evaluations/submissions below 50,000 soft or 100,000 hard slots,
or if quota is unreadable. Existing workers can finish; the already-reserved
controller successor checks again later. Checks are cached for five minutes;
RCC quota reporting itself may lag 15 minutes. This is a reserve, not a promise
that other group members cannot rapidly consume all remaining quota. status.sh
shows the latest storage guard decision. Cleanup can continue while it waits.
This guard creates a small controller log trail; it is not a zero-file pause.

The job budget remains 300 across the user, with a worker cap of 298. Cleanup,
held jobs and controller slots can reduce the number available to fitting.

CHECK
tail -n 40 /home/wdenault/slider_2tissue_quota_resume_2026-11-13/launcher.log
cat /home/wdenault/slider_2tissue_quota_resume_2026-11-13/repair_submission.json
tail -n 60 /home/wdenault/slider_2tissue_quota_resume_2026-11-13/logs/repair_*.out
tail -n 60 /home/wdenault/slider_2tissue_quota_resume_2026-11-13/logs/repair_*.err
bash /project2/mstephens/wdenault/susie_mix_2tissue/code/status.sh

After the repair reports a submitted SQUAREM controller and completes 0:0:
cd /home/wdenault/slider_cleanup_000_022_2026-11-13
sha256sum -c SHA256SUMS
bash start.sh apply

If the launcher reports an unacknowledged submission, do not delete its receipt
or submit blindly. The marker prevents duplicate repair/controller jobs.

Slurm job identity field reference (%Z directory; %o command):
https://slurm.schedmd.com/squeue.html

This is checkpoint recovery and scheduling protection, not a new scientific
experiment. Six passes x 61 batches per arm and scheduled damping are unchanged.
