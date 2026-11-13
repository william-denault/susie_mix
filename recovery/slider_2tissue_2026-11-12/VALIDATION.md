# Validation and practical limits

This bundle has been tested locally with R 4.6.1 and the original scientific
packages, including susieRSlidePrior 0.3.0. It has not been run on RCC or on
the full GTEx data during this preparation. Setup on RCC checks the installed
package versions against the paused workflow and repeats the numerical kernel
preflight before launching experiment fits.

## Numerical checks

* Original 17-point grid: the isolated kernel and cached-heterozygote option
  agree with the installed original fitter for alpha, mu, mu2, joint slider
  posteriors, slider counts and the ELBO (comparison tolerance 1e-9).
* Wider 25-point grid: initialization sums to exactly the requested regional
  masses, and warm starts work after changing the prior.
* Independent Gaussian integration for an L=1, fixed-variance model agrees
  with the fitted SNP-by-slider posterior to 1e-7 for synthetic effects with
  delta = -1.5 and +1.5.
* Twenty L=10 fits, spanning both grids and sample sizes 70 and 150, check
  repeated EM prior updates and that subsequent warm fits reach at least the
  calculated post-M-step variational bound. The fixture includes a SNP forced
  additive by the original rare-genotype rule.

## Data and workflow checks

* A synthetic GTEx-format fixture with Kidney, Blood and Muscle is prepared
  both by the original expression-import workhorse and by the cached version.
  X, y, sample order, SNP order and QC metadata agree exactly. It includes
  duplicate expression symbols (the original first-match rule), frozen
  Ensembl selection, genotype exclusions and library-size/sex/rank processing.
* A four-arm integration run uses actual R model fitting (32 gene fits),
  both grids, warm starts and independently recorded states. Every completed
  worker is called again to verify output reuse. Every map transition is
  serialized/reloaded to simulate controller restart. Cleanup retains the
  required warm/fallback/final fits and the final fit uses the reported prior.
* Python tests cover simplex backtracking, a monotone finite-mixture SQUAREM
  example, fallback, convergence versus evaluation limits, duplicate commits,
  protected cleanup, T/F gene names, receipt checks, current-stage task lookup,
  initial-history rows, the 300-job limit including held/controllers, and
  reserving the successor controller before expensive work.
* Packaging checks cover both SHA256 manifests, ZIP integrity, LF line endings,
  Python 3.6-compatible runtime syntax and bash syntax.

Tests use small synthetic data to check correctness and restart behavior. They
do not establish full-data convergence, an RCC runtime or a speedup factor.
SQUAREM can need backtracking and different starts can reach different local
solutions. A run reaching its evaluation limit is explicitly labelled as such.

The original workflow is paused by holding its controller, not by changing its
files. This bundle never releases that controller or changes original results.

## Test entry points

`python3 -m unittest discover -s tests -p 'test_*.py' -v` runs the Python suite.
`code/preflight.R` is automatically executed in the new RCC project by setup.
The preparation, real-fit and bound tests require a separate temporary project
containing a copy of `code/` and a compiled private kernel under `lib/`.
Set `TWO_TEST_PROJECT` to that disposable test project; do not point these
synthetic-fixture tests at the live RCC experiment folder. Set
`TWO_TEST_RSCRIPT` if Rscript is not on PATH. The original workhorse fixture is
included under `tests/fixtures/` for reproducibility.
