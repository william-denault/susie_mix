Resume cancelled smooth-prior EM: rho=.3 for remaining 001; fixed final 002
2026-11-26

Results remain in:
/project2/mstephens/wdenault/susie_mix/results_slide_prior_smooth_em_2026-11-19

The last supplied heartbeat recorded 18,263 completed genes in pass 000,
10,302 in pass 001, and 95 committed updates. On resume the journal and saved
files are validated; heartbeat counts are not used to decide completion.

Schedule:
  000: retain all fits and updates.
  001: retain completed fits and committed updates. NEW updates use rho=.3.
       Unconsumed completed fits are reused even if computed before this switch.
       Interrupted jobs resume saved tissue checkpoints with their original
       bound priors and numerical controls. An unfinished tissue may need refitting.
  002: after all 000/001 counts are consumed, fit every gene with the SAME final
       prior from 001. No further prior updates.
  003: not run.

Previous .8 updates remain byte-identical. S is carried forward, not reset or
retrospectively recomputed. TRANSITION.json records the exact preserved stage
before the .3 switch. Updates use 300 completions plus a short final 001 group.

Adds final002_2026-11-26; requires unchanged installed inner100 and finish_v2.
Previous code, cached expression, QC, model, priors and historical fits remain.
Only use this adapter's launchers after switching schedules.

L=10; max_iter=100; tol=.001; estimated residual/effect variances. Existing strict
bindings remain unchanged. Final fits retain iteration_cap flags where needed:
a fixed prior does not guarantee numerical convergence under the same budget.

pi-dfreedman / caslake; 24G workers / 48G retries; one CPU; 8G controller.
Rolling target 300 active workers, refill every 60 seconds. Slurm determines
actual concurrency. Pass 002 waits for all 001 genes before starting.

Cancellation recovery:
  * Valid completions are never rerun.
  * Terminal CANCELLED jobs are excluded only from the planning view; original
    records remain. Cancelled 24G tasks resume at 24G; a cancelled 48G retry
    after a genuine 24G failure resumes at 48G.
  * Genuine failures, OOMs and timeouts retain the two-attempt budget.
  * Unknown accounting or still-active tasks are not blindly resubmitted.
  * CANCELLED_TASKS.json records observations; checkpoint files are preserved.
  * The completed finish_v2 gene-262 repair/quarantine is inherited with a
    checksum; its original files/evidence remain in finish_v2_2026-11-24.
  * Committed-receipt audits require exact aggregate equality and native fit
    validation for changed receipts. Genuine scientific changes still stop.
  * New receipts use atomic no-overwrite publication.

Installer refuses if 002/003 already has submitted, bound or saved work. It does
not discard that work. Only registered predecessor controllers may be stopped
for handoff; this adapter never cancels workers or unrelated jobs.

Upload slider_smooth_prior_em_final002_midway3_rcc_2026-11-26.zip to /home/wdenault
on Midway3, then:

cd /home/wdenault &&
unzip -o slider_smooth_prior_em_final002_midway3_rcc_2026-11-26.zip &&
cd slider_smooth_prior_em_final002_midway3_2026-11-26 &&
bash start.sh && bash status.sh

Later: bash status.sh; bash resume.sh; or bash pause.sh to stop refilling and let
active jobs finish. Startup hashes large saved files and may take time. Read
startup.json for progress; earlier heartbeats remain historical until replaced.
Root PAUSED.json fences the original pre-continuous scheduler and must remain.

Final outputs:
  final_priors.csv
  final002_2026-11-26/FROZEN_PRIOR.json
  iteration_002/priors.csv
  iteration_002/results/gene_NNNNNN.rds
  iteration_002/final_results_manifest.csv
  iteration_002/final_fit_diagnostics.csv
  DONE.json

Original four-pass plan.json remains as frozen provenance. This adapter's
schedule/heartbeat cover 000,001,002 only: 54,789 gene-pass fits. Final reporting
checks every final fit's prior and controls.

Plot in RStudio (standalone script; does not submit jobs):
source('/home/wdenault/slider_smooth_prior_em_final002_midway3_2026-11-26/plot_progress_comparison.R')

Or open the R script, edit its top settings and Source or Ctrl+Enter sections.
It reads inputs/source_comparison.rds, verifies its 80%/20% blend against
initial_priors.csv and shows all updates in 000/001. Thick black = unblended
Smooth fit on 17 points; dashed magenta = blended start; thin colours = all EM
updates; navy = latest. Panel and individual titles use normalized tail AUC
under linear interpolation. Grid weights are not a newly estimated density.

No live RCC jobs were submitted during local validation. Startup validates the
actual cluster state before new work is submitted.
