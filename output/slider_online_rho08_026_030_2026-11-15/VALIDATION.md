# Local validation, 2026-11-15

The user supplied live RCC status: stage 196/400 committed, iteration 025 batch
43 with 299/299 saved receipts, no queued jobs, no workflow error marker shown.
Group file use was 7,288,671 against a 7,329,800 soft quota. The previously
planned archive cleanup did not have a COMPLETE.json certificate.

Checks run locally:

- 29 inherited/adapted schedule and restart tests passed on the full 18,263-gene
  fixture. Two additional tests cover cleanup failure leaving EM unsubmitted
  and invalid future plans being rejected before cleanup. The idle continuation
  integration was rerun after adding pre-cleanup plan validation.
- 10 cleanup-coordination tests passed: exact existing scope and fingerprint,
  completion validation, no repeated completed cleanup, unchanged checkpoint,
  apply-only invocation, and precise gate/recovery job identity checks.
- The unchanged archive engine's 17 tests were run with local R 4.6.1: 16 passed,
  one symlink test was skipped because the Windows account cannot create links.
  Tests cover verified archive roundtrips, corruption/source-change refusal,
  interrupted deletion recovery, transaction boundaries, all-directory retention,
  actual R checkpoint inspection and missing/obsolete warm-start rejection.
- Future cohort coverage, exact preservation of all stages through 025, original
  batch membership/order, running-state preservation, 520 total stages, rho=0.8
  throughout 026--030, and controller termination after 030 were checked.
- Fitter, statistical engine, scheduler and worker runtime bytes are unchanged
  from the installed November 10 bundle. Only its README changes. The cleanup
  engine and R inspector are unchanged from the November 13 reviewed engine;
  the new wrapper supplies precise queue exclusions for its gate and watchdog.
- Bash syntax checks passed for the launcher, gate and recovery job. Python
  compatibility checks, ZIP integrity, nested manifests and LF line endings
  are verified during final packaging.

Slurm interactions are mocked. Tests use synthetic files and do not read or
delete production RCC results. No live RCC job was submitted here; SSH requires
interactive authentication. The user will upload the bundle with WinSCP.
The initial test runs exposed fixture-path and mocking typos, which were fixed.
The archive suite initially could not find Rscript; it was rerun using the
installed Rscript path. No model fitting code changed, so no new GTEx fits or
convergence claims are part of this validation.
