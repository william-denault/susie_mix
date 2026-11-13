# Minibatch SQUAREM in the existing two-study RCC project

Destination remains `/project2/mstephens/wdenault/susie_mix_2tissue`.
This is an upgrade of `slider_2tissue_2026-11-12`, not a new data extraction.
It never changes the original `susie_mix` analysis.

## Run

Upload `slider_2tissue_minibatch_rcc_2026-11-12.zip` to `/home/wdenault`, then:

```bash
cd /home/wdenault &&
unzip slider_2tissue_minibatch_rcc_2026-11-12.zip &&
cd slider_2tissue_minibatch_2026-11-12 &&
sha256sum -c SHA256SUMS &&
bash start_upgrade.sh
```

The launcher submits a gate and an after-any recovery job. It verifies the
installed code, holds one pending experiment controller, and lets all already
submitted gene jobs finish. No gene jobs are cancelled. It does not wait for
all remaining genes in the old full-cohort scan to be submitted and fitted.
After a checked, restartable code/state conversion it releases the controller.
If the workflow is already idle, it submits a controller after conversion.
You may close the terminal once the two Slurm IDs are printed.

If all 300 submission slots are occupied, the launcher reports that two slots
are needed and changes nothing; retry after jobs finish. Never submit a second
copy if `launch.json` or `launcher_pending.json` already exists.

## Preserved experiments and work

| Experiment | Grid | Genes | Batches per pass | Genes per batch |
|---|---|---:|---:|---:|
| Kidney_thyroid_start | -1 to 1, spacing 0.125 | 18,026 | 61 | 295–296 |
| Blood_thyroid_start | -1 to 1, spacing 0.125 | 18,207 | 61 | 298–299 |
| Kidney_wide | -1.5 to 1.5, spacing 0.125 | 18,026 | 61 | 295–296 |
| Muscle_wide | -1.5 to 1.5, spacing 0.125 | 18,201 | 61 | 298–299 |

All four priors remain independent. The new runs start from each arm's last
accepted prior (or its original initialization if no update was accepted).
An unfinished full evaluation is archived as unfinished, not silently counted
as a prior update. Its validated gene fits are retained and reused.

The migration records its original state, configuration, code, and histories
under `repairs/minibatch_squarem_2026-11-12/`. The genotype/phenotype cache,
scientific settings, compiled kernel, and initial study definitions are unchanged.
Each same-arm gene fit is either adopted without fitting when the frozen prior
is identical, or used as a warm start under the new prior. No fitted models or
posterior counts are shared between different arms. Missing fits start cold.

## Update rule and budget

Settings are frozen in `settings.json`: **six passes per arm**, 61 balanced
batches per pass, **rho=1 throughout (no additional online-EM damping)**,
and `alpha_max=5`. For every batch update:

```
F_batch(p) = normalize(pooled posterior slider counts at p)
G_batch(p) = F_batch(p)
```

This is the ordinary batch EM map on the prior weights, retaining the existing
free-component posterior-count definition. It has no decreasing learning rate
or unnormalized running-count estimator. The generic rho metadata remains 1
so the history states the method explicitly.
Balanced gene batches are shuffled reproducibly for each pass, visit every
eligible gene exactly once, and remain frozen in the checkpoint. Within a batch,
long observed runtimes are submitted first. Existing 298-worker/300-total-slot
limits, one-minute refill eligibility, queue retries and submission receipts
are preserved. A 299-gene batch can need a second submission wave.

For each batch, compute `p1=G(p0)` and `p2=G(p1)`, form the method-3 SQUAREM
extrapolation, and normally fit `G(proposal)` before accepting. The genes and
rho are identical in all these evaluations and all retries. The extrapolation
is bounded by 5 and backtracked to keep a valid probability vector. The
stabilized proposal's variational bound must match or improve the two-step
fallback on that same batch; after at most three trial evaluations the saved
fallback is used. The bound at an M-step is computed from the fitted
posterior plus the exact prior-weight Q increment.

The four arms rotate after each accepted batch update. One pass means 61
accepted updates per arm, not 61 gene-fit evaluations: an update needs two or
usually three evaluations of approximately 300 genes, and retries can add more.
Updates arrive earlier than with a full-cohort SQUAREM cycle; this does not
guarantee a faster total scan or convergence.

After six passes (366 batch updates per arm), one **full-cohort final refit**
uses the final prior for all genes. It reports the undamped full-data EM-map
residual without changing that prior. The stopping label is `pass_limit`, not
`converged`. This is an experimental stochastic adaptation of SQUAREM: batch
acceptance does not guarantee improvement of the full-data objective. A small
residual on one batch does not establish convergence of the full-data analysis.

The SQUAREM method-3 reference is Du and Varadhan (2020),
[SQUAREM: An R Package for Off-the-Shelf Acceleration](https://www.jstatsoft.org/article/view/v092i07).
Switching to new batches after each step is an experimental adaptation; this
paper is not cited as a convergence guarantee for that adaptation. The
decreasing-rho settings in the supplied mixture example are not used here.
Its separate online-EM reference is
[Cappe and Moulines (2009)](https://arxiv.org/abs/0712.4273).

## Progress and history

```bash
bash /project2/mstephens/wdenault/susie_mix_2tissue/code/status.sh
tail -n 30 /home/wdenault/slider_2tissue_minibatch_2026-11-12/logs/gate_*.out
tail -n 30 /home/wdenault/slider_2tissue_minibatch_2026-11-12/logs/gate_*.err
```

`e0` and `e1` are the two batch maps; `trial` evaluates the proposal; `final`
is the final full-cohort refit. Status reports accepted batch updates, pass,
batch, rho, and current receipt count. Final diagnostics are in each arm's
`studies/<study>/<arm>/status.json` and `FINAL.json`.

The root and arm-specific `prior_history.csv` files retain old rows and append
each accepted update with `iteration` (pass), `batch`, `update`, `rho`, `method`,
`alpha`, gene count, slider value, and weight. Old full-cohort records have
`iteration=0,batch=0` and retain their original cycle/stage. `evaluation_history.csv`
also records rejected trials, gene-evaluation counts and measured wall time.
Only same-batch bounds are comparable; residuals from different batches are noisy.

Automatic cleanup preserves each gene's latest required warm start, the current
batch, fallback fits, all summaries and prior history. Retired full-result files
are removed only from this project's unprotected completed evaluations.
The unfinished pre-upgrade evaluation is retained. No manual deletion is needed.

No package installation, summary-statistic fitting, cohort filtering, tolerance
change, or full GTEx expression/genotype extraction is introduced.

## Code and checks

`runtime/batch_experiment.py` is the restartable batch state machine;
`runtime/engine.R` fits individual-level models and aggregates the batch EM map;
`runtime/run.py` manages Slurm, warm starts, receipts, publication and cleanup.
`runtime/experiment.py` supplies the existing SQUAREM proposal formula.
The gate uses `upgrade.py`, `installation.py`, and `migrate.py`.

See `VALIDATION.md` for the local validation and its limits. Tests and all
runtime sources are included; checksums use Unix line endings throughout.
