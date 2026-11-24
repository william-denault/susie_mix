Fix the informed-prior launcher waiting on a user-held old job
============================================================

The original launcher treated PENDING / JobHeldUser as an active submission
risk. The provided output shows old job 50213600 held by the user, and the new
launcher waiting before submitting any informed-EM controller.

Press Ctrl+C in the terminal where the original bash start.sh is waiting.
Leave job 50213600 held. Upload slider_prior_informed_em_held_fix_rcc_2026-11-16.zip
to /home/wdenault, then run:

  cd /home/wdenault
  unzip slider_prior_informed_em_held_fix_rcc_2026-11-16.zip
  cd slider_prior_informed_em_held_fix_2026-11-16
  bash start.sh

The repair updates minibatch.py in BOTH the extracted launch folder and the
new workflow's installed code, their manifests, and config.json's manifest
hash. It snapshots original bytes in workflows/slider_prior_informed_em/
repairs/held_queue_2026-11-16. Partial writes can be resumed from that journal.
After patching, start.sh invokes the original start.sh --resume automatically.
Wait for 'Submitted controller JOBID' before closing the terminal.

Only a pending job with reason exactly JobHeldUser is treated as idle. Held
jobs remain counted in the 300-job quota. Running jobs, runnable pending jobs,
unknown hold reasons, active workers and near-term controllers remain blocked.
The repair never releases, cancels or alters an old job. It requires an idle,
not-yet-submitted informed run and refuses live/ambiguous work. No EM parameter,
prior, cohort, gene order, batch size or result file is changed. Initialization
000 remains a fixed-prior full scan, then ten online scans use 299/300-gene
batches and rho=0.8. The selected starting prior remains 52% / 3%.

After launch:
  bash /home/wdenault/slider_prior_informed_em_2026-11-16/status.sh

This is a repair ZIP for the already-extracted original bundle, not a new run.
It was tested locally; it has not been applied to RCC by this assistant.
