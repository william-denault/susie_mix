# Validation of the minibatch conversion

The checks below ran locally on 2026-11-12. No RCC jobs were submitted or
changed during development. Runtime fitting remains individual-level slider
SuSiE with the existing scientific settings and private native kernel.

## Automated state, scheduler and migration checks

32 Python tests pass. They cover:

- 61 reproducible balanced batches covering each real-size tissue cohort exactly once;
- fixed batch membership and rho through both maps, proposals and backtracking;
- the delivered rho=1 configuration and absence of premature stopping on a stationary batch;
- independent arms, two pass boundaries, round-robin updates and final refits;
- unfavorable-trial fallback retaining the correct fitted model;
- refusing different-batch/rho aggregates and inappropriate bound comparisons;
- preserving per-gene warm starts, active/fallback results and all histories during cleanup;
- temporary R-save cleanup, foreign paths, modified receipts and gene identifiers `T`/`F`;
- current-stage job assignments, unknown-array rejection and the 300-user-slot budget;
- queue-read timeout retries without treating a timeout as an empty queue;
- holding only an identified pending controller, draining workers, and recovery before release;
- migrating a partially completed full scan without claiming it completed;
- simulated interruption after the code swap, followed by idempotent roll-forward recovery.

## Real R fitting integration

A tiny synthetic fixture using actual individual-level genotype/phenotype
matrices, the installed slider package, both 17- and 25-point grids, and the
delivered undamped rho=1 configuration ran:

- **52 map evaluations / 56 gene-worker executions**, across all four arms;
- two minibatch passes per arm, then a final full refit;
- four exact-prior fit adoptions with no refitting;
- all remaining model fits with validated same-arm warm starts;
- posterior-count updates checked numerically against the configured rho;
- repeated completed workers verified not to rewrite their results;
- state serialization/reload, history publication and cleanup after every map;
- final retained results verified to use the reported final prior.

Additional real-fit checks passed for a wide-grid cold start, rejection of a
warm start from the wrong arm/grid, and publication of undamped-map diagnostics.
The expected rejection deliberately prints an R error in its test log.

Local evidence: `tmp/two_minibatch_undamped_real_validation.log` and
`tmp/two_minibatch_cold_validation.log`. An earlier run with damping is also
recorded in `tmp/two_minibatch_real_validation.log`; that is not the delivered
configuration. These logs are local test artifacts,
not included fitted data or evidence of RCC execution.

## Packaging and limits

The delivered ZIP has verified CRC, nested SHA256 manifests, LF line endings,
Python 3.6 syntax compatibility and shell syntax checks. Its baseline manifest
matches the previously delivered two-tissue runtime.

These tests verify code behavior, not a speedup or convergence on GTEx.
The live upgrade rechecks its exact baseline, ownership and receipts before
changing the checkpoint. R 4.6.1 was used locally; RCC retains R 4.2.0 and its
frozen package versions. The existing native kernel is not rebuilt or changed.

This stochastic, variational adaptation is not covered by a claim of standard
deterministic SQUAREM convergence. Its objective safeguard is batch-local;
the final full refit reports a full-data map residual without labelling a
fixed pass budget as convergence.
