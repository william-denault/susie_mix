# Validation performed locally on November 16, 2026

- Twenty-seven repair tests passed. They cover recorded startup failures, frozen input
  protection, the shared job budget, one extra attempt per unfinished gene,
  interrupted submission recovery, duplicate prevention, and preserving a new
  error instead of clearing it.
- Seven added regression tests cover partial dispatch: three failed arrays for
  the same 20 genes, with 279 genes not yet submitted; all 299 can then complete
  exactly once under the repair and hand off to the existing controller.
  Missing logs for submitted genes, missing submission receipts, contradictory
  worker/result artifacts, and absence of any package-failure evidence still
  stop the repair.
- The supplied susieR 0.16.6 source compiled and installed into a temporary
  private Windows library under R 4.6.1. Its install-time load checks passed.
- A real fit using the unchanged November 10 slider engine and
  susieRSlidePrior 0.3.0 passed with that private susieR 0.16.6. The existing
  synthetic fixture tested warm starts, an online update at rho=0.8, a full
  update, batch provenance, running counts, and prior history.
- The original runtime matches baseline_SHA256SUMS. The repair supplies no
  replacement fitting or scheduler files.
- Python source was checked for Python 3.6 syntax compatibility; Bash entry
  points passed bash -n. ZIP entries and their SHA256SUMS are verified at build
  time and again on RCC before launch.

These are local checks, not an RCC execution. Deployment requires R/4.2.0,
working compilation tools, and the dependencies already available on RCC.
The repair builds privately there, checks all four versions against model.rds,
loads their namespaces, and checks the saved checkpoint before retrying workers.

The R source and fitting engine are unchanged from version 1. Their build and
real-fit results listed above are retained; version 2 changes the repair audit.

The model froze package versions, not every transitive dependency or the
historical susieR commit. The included release restores the recorded susieR
version. The existing susieRSlidePrior installation is not changed.
