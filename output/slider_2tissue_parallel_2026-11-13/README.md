# Parallel scheduling for the four two-tissue experiments

This upgrade targets the existing `/project2/mstephens/wdenault/susie_mix_2tissue`
project after `slider_2tissue_damping_2026-11-12`. It changes scheduling, not the
scientific algorithm. All four independent experiments can now have a current
evaluation, sharing a total cap of 298 gene workers and 300 user job slots.

Each arm still finishes its own e0 evaluation, then e1, then the safeguarded
SQUAREM trial (when needed), on exactly the same batch. It does not start its next
phase or batch early. Different arms may finish in any order. Spare slots are
allocated to arms with fewer active workers; longest observed gene runtimes are
submitted first within each arm. The controller refreshes Slurm before each array
submission and reserves newly acknowledged arrays even if squeue visibility lags.

The six passes, 61 batches per pass, frozen gene cohorts, prior grids, alpha cap,
objective safeguard, and each arm's scheduled damping are unchanged:
`rho(t) = 0.25 * (20 / (20 + t - 1))^0.6`. Existing damping boundaries and counters
are preserved. The four arms retain separate priors and warm starts. Final full
refits still use rho=1 for a diagnostic, without updating the accepted prior or
claiming convergence. The R fitter, native kernel, and Slurm submission/retry
helpers are byte-identical to the preceding bundle.

## Install on RCC while the run is active

Upload `slider_2tissue_parallel_rcc_2026-11-13.zip` to `/home/wdenault`, then:

```bash
cd /home/wdenault &&
unzip slider_2tissue_parallel_rcc_2026-11-13.zip &&
cd slider_2tissue_parallel_2026-11-13 &&
sha256sum -c SHA256SUMS &&
bash start_upgrade.sh
```

The launcher requires two free submission slots. It submits a gate and an
`afterany` recovery job. The gate verifies the installed code, holds only a
verified pending controller, lets every submitted gene job finish, installs the
upgrade, and releases that same controller. No gene jobs are cancelled. If the
workflow is idle without an error, it can install and submit a controller instead.
An existing ERROR or ambiguous submission stops installation for inspection.

A snapshot of the old code/configuration/state/history and the transaction plan
are retained in `repairs/parallel_arms_2026-11-13/`. Installation is restartable
across a code/configuration/checkpoint write interruption. Large fits are neither
copied nor recompressed, and valid completed receipts are reused.

## Check progress

```bash
tail -n 40 /home/wdenault/slider_2tissue_parallel_2026-11-13/logs/gate_*.out
tail -n 40 /home/wdenault/slider_2tissue_parallel_2026-11-13/logs/gate_*.err
bash /project2/mstephens/wdenault/susie_mix_2tissue/code/status.sh
squeue --user=wdenault -o "%.18i %.38j %.12T %R"
```

After installation, status says `Four independent arms share up to 298 workers`
and shows a Current line for each active arm, including its phase and receipt
count. Worker counts include pending jobs; actual simultaneous execution remains
subject to Slurm availability/QOS. There can still be small gaps or periods below
298 when all current evaluations are near completion. This upgrade reduces idle
capacity between independent experiments; it does not eliminate the two or
three evaluations normally needed for each accepted SQUAREM batch update.

Accepted updates are counted separately for each arm. One online-EM batch update
previously required one map evaluation; a SQUAREM update usually requires two EM
map evaluations plus one trial, sometimes additional trials. Warm starts can make
later evaluations cheaper. Compare elapsed time and prior progress per arm, not
just array count or the number of displayed history rows.

## Checkpoint and cleanup

`state.json` now has `parallel_version=1`, `currents` keyed by arm index, and a
monotone `next_stage` allocator. `stage` is the largest committed evaluation ID,
not the number of committed evaluations. History remains in commit order, with
unchanged per-arm iteration, batch, update, rho and method fields. Evaluation IDs
may therefore be out of numerical order in the history. `current` is null; custom
monitoring scripts should use `currents` or the supplied status script.

The pre-upgrade current evaluation is retained verbatim, including its directory,
input prior and start time. Newly allocated IDs avoid all existing evaluation
directories. Cleanup protects every arm's current evaluation and all per-gene warm
sources, including e0/e1 results needed by an unfinished proposal. It retires only
unprotected, already-aggregated full result files; histories, summaries and inputs
remain. No fitted prior is borrowed from another experiment.

Keep editable plotting scripts under `analysis/`. Files inside `code/` remain
checksum protected. This bundle does not overwrite `analysis/plot_convergence.R`.

## Validation

See VALIDATION.md for local synthetic checks and their limits. No RCC submission,
GTEx refitting, or live result modification is performed when building this ZIP.
