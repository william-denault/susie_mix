# Resume the 27-tissue online EM through 030

Upload slider_online_rho08_026_030_rcc_2026-11-15.zip to /home/wdenault using
WinSCP, then run:

```bash
cd /home/wdenault &&
unzip slider_online_rho08_026_030_rcc_2026-11-15.zip &&
cd slider_online_rho08_026_030_2026-11-15 &&
sha256sum -c SHA256SUMS &&
bash start_upgrade.sh
```

Once the gate and recovery job IDs print, Slurm owns continuation; the terminal
may close. Do not launch the older full-repair coordinator or EM controller
alongside this bundle. The two-tissue SQUAREM workflow is not modified or started.

1. Finish the previously prepared archive plan of 2,663,744 obsolete loose files
   (under 6 GiB), without another inventory or selecting additional files.
   Archives are read back and checksum-verified before loose copies are removed.
   Every directory, scientific history, restart dependency and iteration 023
   onward is preserved. Completed cleanup is recognized and not repeated.
2. Verify the installed November 10 runtime, frozen plan and checkpoint. Preserve
   all 215 stages through 025; change only the future schedule.
3. Resume 025 at rho=0.8, then run 026--030 with 61 minibatches each at rho=0.8.
   Replace the old taper and final full-data EM steps, stopping after 030.

The reported state has stage 196 committed (025 batch 42), with batch 43 already
holding 299/299 saved gene receipts. Those outputs are retained and reused.
Each of the five extra scans covers all 18,263 genes: 24 batches of 300 and 37 of
299. All original batch assignments and within-batch ordering are preserved,
including the unused 029/030 online plans retained by the previous taper bundle.
The new plan has 520 stages, with 324 remaining from stage 196.

No fitter, statistical update, memory allocation or scheduler code changes.
The worker cap remains 298 under the shared 300-job budget. Existing result
retention and history publication continue. Completion is not a convergence test.

Check progress:

```bash
tail -n 40 /home/wdenault/slider_online_rho08_026_030_2026-11-15/logs/gate_*.out
tail -n 40 /home/wdenault/slider_online_rho08_026_030_2026-11-15/logs/gate_*.err
bash /project2/mstephens/wdenault/susie_mix/workflows/slider_online_015_025/code/status.sh
```

After installation, status shows 026--030 online, 61 updates each, rho=0.8, and
520 stages. The CSV summary refreshes on the next controller. Old code/config
and transaction records remain under repairs/rho08_026_030_2026-11-15/ inside
the workflow. The user's local CSVs remain unchanged.

The bundle requires other jobs to stay stopped during cleanup. It rejects
changed cleanup scope, unknown errors, unresolved submissions or started 026
work. Errors and submission receipts are preserved. On failure, inspect logs;
do not delete receipts or run an older launcher. The afterany recovery job can
finish interrupted schedule installation but does not silently retry a failed
cleanup. The archive journal supports a later reviewed retry without repacking
already verified groups. Actual RCC execution requires uploading this bundle.
