# Validation — 2026-11-13

48 automated tests passed with the local Python runtime:

```bash
python3 -B -m unittest discover -s tests -p 'test_*.py'
```

Coverage includes:
- Serial versus arbitrarily interleaved execution: identical per-arm prior
  histories, batches, rho values, proposal decisions and final diagnostics.
- Out-of-order map commits; restart after every map; unique durable evaluation
  IDs; rejection of duplicate commits and mismatched priors/phases.
- An entire four-arm scheduler run through batch updates and final refits with
  simulated Slurm completions in random order, reloading state every turn.
- Fair global allocation (75/75/74/74 initially when all arms have work), using
  capacity from idle or nearly completed arms; longest-runtime-first ordering
  retained from the existing submission routine.
- 298-worker/300-user-job limits; external jobs; controller/successor reservation;
  delayed visibility of both acknowledged arrays and successor controllers.
- Current-stage task indexes, separate concurrent arm assignments, rejection of
  unknown arrays, receipt identity, and modified saved outputs.
- Cleanup protection for every current evaluation and per-gene warm source;
  hidden temporary file cleanup; foreign/unknown files are rejected.
- Installed checkpoint migration without changing priors, batches or damping;
  code, configuration and state write interruptions recover by rolling forward;
  external checkpoint modifications are not overwritten.
- Verified controller hold/drain/release; no gene job cancellation; queue retry
  behavior and durable successor reservation remain covered.

A real individual-level R integration test also passed on a tiny synthetic
fixture with four arms and both 17-point and 25-point grids:

- 28 map evaluations, 32 gene-worker invocations and four exact-prior adoptions.
- A completed pre-upgrade e0 checkpoint was retained without rewriting its fit.
- Independent arms completed out of evaluation-ID order.
- Every worker was invoked again to verify receipt-based reuse without refitting.
- Damped counts were checked against the exact weighted update formula.
- Cleanup ran after every commit; warm starts survived across batches.
- All four final full refits retained the accepted prior and saved diagnostics.

Run `tests/run_real_validation.py` with `TWO_SOURCE_FIXTURE` pointing to the
prepared tiny synthetic release-validation fixture and `TWO_TEST_RSCRIPT` set to
Rscript. The large GTEx cache is not a substitute for this test fixture. The local
run used R 4.6.1; production RCC uses its existing R 4.2.0 environment unchanged.
The test emitted existing package advisory messages and Windows locale warnings;
it exited successfully. No summary-statistic fitting was introduced.

All Python files parsed with Python 3.6 grammar. Shell scripts passed `sh -n`.
The baseline manifest matches the previously delivered damping ZIP. Within the
runtime, only `run.py`, the cleanup protection function in `batch_experiment.py`,
and the new `parallel_arms.py` differ. The R engine, fitter, native code, serial
SQUAREM calculation and Slurm submission/queue-retry helpers are unchanged.

The ZIP has LF line endings, verified top-level and nested SHA-256 manifests and
verified ZIP CRCs. No live RCC jobs were submitted in validation. These checks
establish checkpoint and scheduling behavior on controlled tests; they do not
predict GTEx throughput, remove Slurm limits, or guarantee statistical convergence.
