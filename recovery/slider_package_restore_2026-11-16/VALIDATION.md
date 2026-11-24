# Validation performed locally on November 16, 2026

- Twenty repair tests passed. They cover recorded startup failures, frozen input
  protection, the shared job budget, one extra attempt per unfinished gene,
  interrupted submission recovery, duplicate prevention, and preserving a new
  error instead of clearing it.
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

The model froze package versions, not every transitive dependency or the
historical susieR commit. The included release restores the recorded susieR
version. The existing susieRSlidePrior installation is not changed.
