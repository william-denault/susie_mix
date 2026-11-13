# Validation of the scheduled-damping upgrade

Local checks on 2026-11-12; no RCC jobs or live data were changed.

## Automated tests

40 Python tests passed. They cover the exact rho schedule from the supplied example; per-arm schedule
boundaries; preserving an e0, e1 or trial already started; continuity across
passes and restart serialization; fixed rho and membership during backtracking;
falling back without changing the counter twice; retaining the six-pass budget;
untouched state/frozen inputs/results/history during installation; interrupted
code/config transactions and idempotent recovery; and refusal of modified inputs.

The inherited scheduler/receipt/cleanup tests cover queue timeouts, user-slot
limits, controller reservation, unknown submissions, warm-source preservation,
gene identifiers T/F, and holding/draining jobs without cancellation.

## Real-fit integration

The local synthetic fixture uses actual individual-level fits and both 17- and
25-point grids. It creates a completed undamped e0 worker before upgrading,
checks that its output is reused unchanged, completes that update at rho=1,
and checks new updates against the scheduled damped count formula. It exercises
all four arms, warm starts, history publication, cleanup, worker replay and final
full-cohort refits. The test uses two tiny batches per arm; it does not fit GTEx.

It passed with **28 map evaluations, 32 gene-worker executions and four
exact-prior adoptions**, including the preserved pre-upgrade e0 result.

Evidence log: `tmp/two_scheduled_damping_real_validation.log` (local, not bundled
fitted data). R 4.6.1 is used locally; RCC continues to use its frozen R 4.2.0
packages and existing native kernel. No R fitter, likelihood or kernel changes
are made by this upgrade.

## Packaging and limitations

The final ZIP is checked for CRC/content, LF, nested SHA256 manifests, Python 3.6
syntax, shell syntax and an exact baseline match to the earlier minibatch ZIP.
These tests check implementation and recovery behavior, not improved convergence
or runtime on GTEx. The objective safeguard is batch-local. The final diagnostic
uses the full undamped map; reaching the pass budget is not called convergence.
