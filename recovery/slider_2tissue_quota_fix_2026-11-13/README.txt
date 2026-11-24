Fix RCC quota command resolution and resume the stopped two-tissue SQUAREM.

CAUSE
The interactive login alias runs /project2/rcc/rupat/bin/quota.py.
The old Python subprocess instead resolved /software/bin/quota, which invokes
missing /srv/adm/gpfsquota. Repair 50152725 stopped at that check, before the
checkpoint audit, installation or controller submission.

RUN ON RCC
Upload slider_2tissue_quota_fix_rcc_2026-11-13.zip to /home/wdenault, then:
cd /home/wdenault
unzip slider_2tissue_quota_fix_rcc_2026-11-13.zip
cd slider_2tissue_quota_fix_2026-11-13
sha256sum -c SHA256SUMS
bash start_repair.sh

This is a complete replacement recovery bundle in a new directory. Leave the
previous bundle and failed job logs in place. The launcher checks its receipt
and accounting for job 50152725 (FAILED 1:0), checks the explicit RCC quota
command, confirms planning job 50152381 completed, and submits ONE repair job.
The successful cleanup inventory is reused, not recomputed. A saved submission
receipt or unresolved submission marker prevents duplicate repair submission.

The repair checks quota again on the compute node before auditing or changing
the workflow. Both this check and ongoing controller checks use the absolute
RCC script path. Underlying command stderr is retained if a check fails.
No fallback to the broken quota wrapper and no quota bypass is used.

PRESERVED RECOVERY BEHAVIOR
The repair audits frozen inputs, current worker registrations, saved outputs
and warm starts. It grants only one additional attempt for each reviewed,
unfinished gene whose exhausted attempts are attributable to the quota failure.
Other errors stop recovery. Valid saved fits and receipts are reused; no gene
is skipped. Histories, priors, batch order, damping, cohorts and SQUAREM fitting
code remain unchanged. Six passes x 61 batches per arm continue from checkpoint.
Backups and audit: susie_mix_2tissue/repairs/quota_resume_2026-11-13/.

The original cleanup bundle receives the same reviewed queue exception as the
previous recovery package: only independent two-tissue jobs with exact names,
script paths and working directory may run alongside cleanup. The original
27-tissue EM remains paused. All iteration directories are retained; 023 and
later, SuSiE/mix results, histories and restart dependencies remain protected.
This recovery submits no cleanup apply job and removes no old result files.

Initial restart requires 100,000 files of soft headroom and 200,000 of hard
headroom. Ongoing monitoring defers new work below 50,000 soft or 100,000 hard
headroom, or when quota cannot be read. Checks are cached for five minutes;
RCC's report itself may lag 15 minutes. Existing workers can finish and the
reserved successor checks again later. These reserves cannot prevent other
group users rapidly consuming quota. The user-wide job budget remains 300.

CHECK
cat /home/wdenault/slider_2tissue_quota_fix_2026-11-13/repair_submission.json
tail -n 60 /home/wdenault/slider_2tissue_quota_fix_2026-11-13/logs/repair_*.out
tail -n 60 /home/wdenault/slider_2tissue_quota_fix_2026-11-13/logs/repair_*.err
bash /project2/mstephens/wdenault/susie_mix_2tissue/code/status.sh

After repair reports a submitted SQUAREM controller and completes 0:0, the
already planned cleanup can be applied separately:
cd /home/wdenault/slider_cleanup_000_022_2026-11-13
sha256sum -c SHA256SUMS
bash start.sh apply

Do not run the old cleanup apply concurrently with the repair installation.
Once the repair succeeds, its updated queue guard permits independent SQUAREM.
If submission is ambiguous, retain its marker; do not blindly submit again.

RCC quota reference: https://docs.rcc.uchicago.edu/storage/main/
Job identity fields: https://slurm.schedmd.com/squeue.html
