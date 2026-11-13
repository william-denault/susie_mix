# Scheduled damping for the running two-study minibatch SQUAREM workflow

Destination: `/project2/mstephens/wdenault/susie_mix_2tissue`.
Baseline: the delivered `slider_2tissue_minibatch_rcc_2026-11-12.zip`.
This is an upgrade of that running workflow, not a new experiment or restart.

## Install on RCC

Upload `slider_2tissue_damping_rcc_2026-11-12.zip` to `/home/wdenault`, then:

```bash
cd /home/wdenault &&
unzip slider_2tissue_damping_rcc_2026-11-12.zip &&
cd slider_2tissue_damping_2026-11-12 &&
sha256sum -c SHA256SUMS &&
bash start_upgrade.sh
```

It is safe to launch while the current experiment runs. The gate waits for any
preceding upgrade to finish, holds one verified pending experiment controller,
and lets all already-submitted gene jobs finish. It cancels no jobs. It then
installs the schedule and releases that controller, or submits one if idle.
The after-any recovery job handles an interrupted installation. Close the
terminal after the gate and recovery job IDs are printed.

Two submission slots must be available. If the launcher says they are not,
it changes nothing; retry later. If `launch.json` or `launcher_pending.json`
exists, do not launch a second copy: inspect that submission instead.
The gate verifies the exact installed baseline. An unexpected version, existing
ERROR.json, or unresolved submission causes it to stop without guessing.

## The damping rule from the supplied example

For each experiment separately:

```
rho(t) = 0.25 * (20 / (20 + t - 1))^0.6
G_batch(p) = (1 - rho(t)) * p + rho(t) * F_batch(p)
```

`F_batch` is the existing normalized pooled posterior-count EM map for the
slider-prior weights. SQUAREM accelerates `G_batch`. The schedule acts inside
each of the two maps and the stabilized trial; it is not a final blend applied
after an otherwise undamped SQUAREM proposal. The same genes and rho are used
throughout that update, including all backtracking trials.

- `t=1` at the first **unstarted batch update** after installation for that arm.
- An update already underway keeps rho=1 for all remaining e0/e1/trial phases.
  A completed e0 followed by a not-yet-created e1 is still the same started update.
- `t` increments once per accepted batch update, including a fallback update.
  It does not increment per worker, map evaluation, retry, or another arm's update.
- The counter persists across pass boundaries and restarts; it does not reset
  at the next complete gene-set scan.
- The first damped update has rho=0.25. At t=61 rho is approximately 0.109.

The schedule settings come from the user's Gaussian-mixture example; they are
not a paper-prescribed optimum for GTEx. This remains an experimental minibatch
adaptation of SQUAREM. A small damped change does not establish convergence.
The final full-cohort refit still uses rho=1 to report an undamped full-data map
residual, without updating the final prior.

## Preserved analysis

The four independent arms remain Kidney/Thyroid start, Blood/Thyroid start,
Kidney/wide grid, and Muscle/wide grid. The **six-pass total budget and 61 batches
per pass are unchanged**. This does not add six new passes. Existing batch
memberships, shuffle seeds, alpha cap=5, three-trial bound safeguard, cached
individual-level inputs, scientific fitting settings, worker limits and cleanup
rules are retained. No summary-statistic fitting is introduced.

Installation does not rewrite `state.json`, frozen evaluation inputs, results,
receipts or existing history. Validated completed workers are reused, and the
current SQUAREM cycle continues normally. Warm-start models and per-gene pointers
remain intact. The new frozen configuration specifies a separate starting update
for each arm; the gate prints those boundaries when it installs the upgrade.

## Progress and audit

```bash
bash /project2/mstephens/wdenault/susie_mix_2tissue/code/status.sh
cat /project2/mstephens/wdenault/susie_mix_2tissue/damping_schedule.json
tail -n 30 /home/wdenault/slider_2tissue_damping_2026-11-12/logs/gate_*.out
tail -n 30 /home/wdenault/slider_2tissue_damping_2026-11-12/logs/gate_*.err
```

Status shows pass/batch, rho and the schedule counter. The root and arm-specific
`prior_history.csv` and `evaluation_history.csv` keep iteration, batch, method,
rho and add `damping_step`. It is 0 for earlier undamped work and the final refit,
and starts at 1 for the new schedule. Existing parameter values/history rows are
preserved when the controller next republishes these files with the added column.

The upgrade record and backups are under
`repairs/minibatch_damping_2026-11-12/`, including the pre-upgrade code, config,
state and histories. `damping_schedule.json` records each arm's exact boundary.
`minibatch_config.json` locks the new configuration by checksum.

See `VALIDATION.md` for checks and limits. `runtime/batch_experiment.py` defines
the schedule and update boundaries; `runtime/run.py` publishes history/status;
`migrate.py` plans the boundaries without reinitializing fitted state.
The R fitting/aggregation code is byte-identical to the prior bundle: it already
supports fixed rho within an evaluation. All runtime code is included for a
self-contained installation, with LF line endings and SHA256 manifests.
