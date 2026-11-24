Slider smooth-prior EM: 100 inner iterations from pass 001 -- 2026-11-23

Upload slider_smooth_prior_em_inner100_midway3_rcc_2026-11-23.zip, then:
cd /home/wdenault &&
unzip -o slider_smooth_prior_em_inner100_midway3_rcc_2026-11-23.zip &&
cd slider_smooth_prior_em_inner100_midway3_2026-11-23 &&
bash start.sh && bash status.sh

Existing results remain at:
/project2/mstephens/wdenault/susie_mix/results_slide_prior_smooth_em_2026-11-19

The requested "next iteration" is the next full pass, iteration_001.
New, unbound fits in iteration_001, iteration_002 and iteration_003 use:
  L=10, max_iter=100, tol=0.001
These are the defaults of this run's susieRSlidePrior::susie entry point.
The basic susieR entry point has a different tolerance default. The controller
checks the installed slider defaults on a compute node before handoff.

Pass 000 keeps max_iter=5000 / tol=1e-5. Already submitted old-runtime workers,
existing completed fits, and previously bound partial fits retain their original
controls, even if they belong to a later pass. They are not cancelled or refitted.
Thus a pass already in flight at installation can contain documented strict and
capped fits. This update does not redo earlier work or promise a uniform budget
for fits already submitted before installation. New bindings record exact controls.

A finite, valid posterior that reaches iteration 100 without convergence is
labelled iteration_cap, with converged=FALSE kept in both the RDS and receipt.
Its counts enter the approximate E-step. It is not retried for nonconvergence.
If it converges earlier, it is labelled ok. Invalid/nonfinite fits still fail.
This is deliberately approximate fitting; reaching 100 does not establish
convergence or unchanged posterior accuracy compared with the strict fits.
No convergence flags are forged. ELBO, niter and controls remain in receipt audit.

Everything else stays the same: estimated residual and effect variances,
QC and cached expression, per-gene previous-pass warm starts, 17-point grid,
the existing starting priors, rho=0.8, groups of 300 completions, four passes,
300-active-worker target, 60-second refill, pi-dfreedman/caslake, one CPU,
24G workers and 48G OOM retries. Retries retain the bound prior and controls.
Already checkpointed capped tissues are reused on a retry, without another fit.

Installation only adds inner100_2026-11-23/code and provenance. The new
controller replaces exact registered old controller jobs after it starts.
No gene job is stopped, cancelled, released or requeued. The old run continues
while the new controller is pending. Original code, config.json, model.rds,
priors, receipts and the durable EM update journal are preserved.
The new controller uses that journal and resumes without resetting or duplicating
updates. The old continuous scheduler config stays intact for inherited workers.
The original online_core.py and continuous.py are vendored without changes.

Use this bundle's launchers after installation:
  bash status.sh
  bash resume.sh     # restart a failed controller; no reset/recompute
  bash pause.sh      # stop refilling; current gene jobs finish

Root prior_history.csv, latest_priors.csv, iteration_summary.csv and heartbeat.json
stay at their existing locations; the existing plotting scripts continue to work.
Numerical settings per new gene task are stored under:
  inner100_2026-11-23/bindings/NNN/gene_NNNNNN.json
Each new completion receipt includes fit_controls, n_converged and n_iteration_cap.
Original receipts are accepted unchanged. Output report script: check_budget.py.

No production RCC execution is available from the local laptop. See VALIDATION.txt
for local native-R and scheduler tests. Slurm still determines running capacity.
