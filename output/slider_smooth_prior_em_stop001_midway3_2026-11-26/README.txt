Finish iteration 001, then STOP
2026-11-26

For the smooth-informed SuSiE slider EM at:
/project2/mstephens/wdenault/susie_mix/results_slide_prior_smooth_em_2026-11-19

This replaces the earlier plan to run a fixed-prior iteration 002.
It finishes all 18,263 genes in iteration 001 and incorporates all outstanding
posterior counts, including the final short minibatch. New updates use rho=.3.
It then exports the learned prior and stops. It never submits 002 or 003.

Previously committed updates stay byte-identical, including .8 updates and any
.3 updates already made by the final002 bundle. Completed fits and running gene
jobs are retained; only registered predecessor controllers are replaced.
The final002 bundle need not have been installed: direct upgrade from finish_v2
is also supported. Installed inner100 and finish_v2 must remain unchanged.

Unchanged: L=10, max_iter=100, tol=.001, original QC/expression cache, estimated
variances, pi-dfreedman / caslake, 24G workers / 48G retries, one CPU, 8G controller,
rolling target 300 active workers and 60-second refill. Existing strict bindings
retain their previous numerical controls. Finite iteration-cap fits retain flags.

Important scientific distinction: the final iteration-001 gene fits used the
online prior available when each gene was bound. They were not all refitted under
the final learned prior. The results manifest records each actual prior version.

Upload slider_smooth_prior_em_stop001_midway3_rcc_2026-11-26.zip to /home/wdenault
on Midway3, then:

cd /home/wdenault &&
unzip -o slider_smooth_prior_em_stop001_midway3_rcc_2026-11-26.zip &&
cd slider_smooth_prior_em_stop001_midway3_2026-11-26 &&
bash start.sh && bash status.sh

No manual scancel is needed. If an old controller is still running, the new
controller replaces only registered old controllers, preserving gene workers.
If 002/003 already has submitted/bound/saved work, installation refuses instead
of silently discarding that work; report its output for review.

Use this bundle's status.sh and resume.sh thereafter. pause.sh stops refilling
immediately and lets active jobs finish; it does NOT mean finish the whole pass.
The normal start/resume schedule automatically finishes 001 before stopping.
A queued successor controller exits without further work once DONE.json exists.

Startup validates saved receipts/results and may take time. Its startup.json
reports progress. Existing heartbeat counts may be historical until republished.
The root PAUSED.json remains as a fence for the pre-continuous scheduler.

Cancellation and earlier repair handling is retained:
- CANCELLED attempts resume without spending a failure/OOM retry.
- Saved per-tissue checkpoints and original bindings are reused.
- Genuine failures retain their 24G/48G limit; unknown accounting waits.
- Completed finish_v2 gene-262 quarantine/repair is inherited with its checksum.
- Changed committed receipts require exact aggregate equality and native-fit
  validation; scientific changes still stop. New receipts cannot be overwritten.

Outputs at completion:
  latest_priors.csv                       latest learned prior
  learned_priors_after_001.csv             explicit final 001 prior export
  iteration_001/learned_priors.csv          identical prior export
  iteration_001/results/gene_NNNNNN.rds    preserved/completed gene fits
  iteration_001/completed_results_manifest.csv  per-gene result/prior identities
  iteration_001/fit_diagnostics.csv        per-tissue convergence/cap/QC counts
  stop001_2026-11-26/END_PRIOR.json         prior hash and final learned stage
  DONE.json                               stopped_after_iteration: 1

No end-prior export overwrites iteration_001/priors.csv. Root prior_history.csv
retains all committed updates. The original four-pass plan.json is unchanged
provenance; this adapter's actual scope is 000 and 001 (36,526 gene-pass fits).

The supplied plot_progress_comparison.R is a standalone RStudio script showing
the original Smooth fit, blended starting prior, and all 000/001 updates.

No live cluster jobs were submitted during local validation.
