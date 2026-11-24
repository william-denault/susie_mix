Continuous smooth-prior slider EM -- Midway3 -- 2026-11-20

Upload slider_smooth_prior_em_continuous_midway3_rcc_2026-11-20.zip, then:
cd /home/wdenault &&
unzip -o slider_smooth_prior_em_continuous_midway3_rcc_2026-11-20.zip &&
cd slider_smooth_prior_em_continuous_midway3_2026-11-20 &&
bash start.sh && bash status.sh

This updates only:
/project2/mstephens/wdenault/susie_mix/results_slide_prior_smooth_em_2026-11-19

What happens
start.sh installs an independent controller adapter and submits a 4G handoff
controller to pi-dfreedman / caslake. The old run continues while it is queued.
When the new controller starts, it verifies the frozen original bundle,
environment and cached inputs. It replaces only registered old controllers
(including their dependency successors), leaving every gene task running or
pending. It holds the original controller lock and keeps its pause fence.
No worker is cancelled, requeued, moved to another account, or restarted.

The original code, configuration, model, expression cache, input priors,
completed fits and partial gene checkpoints remain in place. The original
STATE.json is retained at handoff for compatibility with inherited workers.
An interrupted durable legacy commit is recovered before migration is saved.
Existing unconsumed completions enter the next completion-driven update.
Counts already used by a legacy commit are never counted a second time.

Scheduling and model
Target: 300 active worker tasks, including inherited running/pending tasks.
The controller refills every 60 seconds. Actual running jobs depend on Slurm
resources, priority and user limits; the software cannot guarantee 300 running.
Memory stays 24G on first attempt and 48G on the single retry. PLINK uses
18432 / 36864 MiB. Account pi-dfreedman, partition caslake, one CPU per worker.
All-user active slots (including unrelated held/pending jobs) are counted
against the 1000-slot budget. A failed queue query is never treated as empty.

The native L=10 fitter, estimated variances, tolerance, maximum iterations,
genotype QC, phenotype preprocessing and posterior-count calculation are
unchanged. The only R engine change is selecting the immutable per-fit prior
file explicitly. Each new fit freezes the latest published prior when its
worker starts. A retry keeps the same prior and reuses its tissue checkpoints.
Inherited fits keep the original prior. Each gene's later passes warm-start
from its own completed previous-pass fit.

The scheduler retains the original shuffled gene order within each pass.
Earlier-pass work takes priority. Once it is dispatched, the next pass may
start genes whose own previous-pass fits are complete and no longer running.
This fills slots near pass boundaries too. Each of 18,263 genes is still fit
exactly once in each of four passes, iteration_000..003. The total remains
73,052 gene-pass tasks, including all completed/in-flight work at handoff.

Prior updates now use the next 300 validated completions, in completion-time
order, across pass boundaries. There is no wait for a preassigned gene batch.
S_new = 0.2*S_old + 0.8*(summed posterior counts / actual group size), followed
by normalization within tissue, exactly as in the original online count helper.
The original running S and initial smooth priors are preserved. No additional
floor or uniform blend is applied after initialization.
If migration occurs before the first update: 243 groups of 300, then the final
152 completions, for 244 updates. A previously committed history is retained;
the remaining update count is computed from the remaining gene-pass tasks.
Only the final overall remainder is smaller than 300; no gene is discarded.

This is asynchronous online EM: a group can include fits made under different
prior versions. It is not identical to the previous synchronous algorithm and
does not promise a monotonically increasing observed likelihood. Completion
order also favours faster fits early in a run. Every commit records the prior
version range and maximum lag; late results are included exactly once.

Recovery and monitoring
Use this new bundle's scripts after handoff, rather than the old launcher:
bash status.sh
bash resume.sh       # idempotent controller restart; no duplicate worker jobs
bash pause.sh        # stop refilling, let current jobs finish, retain remainder

source('/home/wdenault/slider_smooth_prior_em_continuous_midway3_2026-11-20/check_progress.R')

Adapter state is under results_slide_prior_smooth_em_2026-11-19/continuous_2026-11-20:
  MIGRATION.json        immutable handoff state and legacy input bindings
  STATE.json            current asynchronous state and consumed task identities
  updates/update_*.json durable commits, exact receipt hashes, counts, prior lag
  priors/prior_*.csv    immutable prior versions
  bindings/            per-gene prior bindings (one small file per new fit)
  heartbeat.json       per-pass completions, running/pending workers, updates
  jobs/, logs/, errors/ orchestration records and diagnostics

Fits and completion receipts remain under iteration_XXX/results and completed.
Root prior_history.csv, prior_history_long.csv, latest_priors.csv, heartbeat.json
and iteration_summary.csv are maintained by the new controller. Root STATE.json
and the original plan/batches are legacy records, not the new scheduler's state.
An update spanning passes is labelled by its highest contributing pass in the
plot history; the durable commit records all contributing task/pass identities.
Do not interpret the old balanced 299/300 batch plan as the current update plan.

The controller uses an atomic commit journal, then publishes the state pointer.
After interruption it replays and verifies the journal without double counting.
Ambiguous sbatch acknowledgements are reconciled, not blindly resubmitted.
If both worker attempts fail, new submissions stop and existing workers remain
untouched; inspect errors before resume. Resume does not reset exhausted retries.
The original preflight is reused. There is no new full-cohort initialization.

Validation was performed locally using simulated Slurm and real native L=10
fits on synthetic cached data. Production RCC execution starts when you run
start.sh. See VALIDATION.txt for the checks and their limits.
