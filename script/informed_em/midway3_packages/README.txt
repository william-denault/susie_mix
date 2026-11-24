Midway3 private package setup and three-gene smoke test
=====================================================

The first smoke test established that the Midway3 R environment lacks
susieRSlidePrior 0.3.0, has older data.table/matrixStats, and cannot load
RcppZiggurat because libgsl.so.25 is missing. No gene tasks were submitted.

This self-contained follow-up creates a new private library and smoke workspace
on Midway3 scratch. It does not change the old smoke bundle/workspace, any
shared run library, the Midway2 controller or EM results/checkpoints.

Upload slider_prior_informed_midway3_packages_rcc_2026-11-17.zip to Midway3,
then from its login node:
  cd /home/wdenault &&
  unzip slider_prior_informed_midway3_packages_rcc_2026-11-17.zip &&
  cd slider_prior_informed_midway3_packages_2026-11-17 &&
  bash start.sh

If home storage is tight, upload/unzip under /scratch/midway3/wdenault instead;
the bundle can run there unchanged. In either case all installations, logs and
test outputs go to:
  /scratch/midway3/wdenault/slider_prior_informed_midway3_packages_2026-11-17_baseline/

The setup job uses caslake, pi-dfreedman, two CPUs, 16G and a two-hour limit.
It loads R/4.2.0 and the cluster's gsl module, then builds the supplied source
archives in the private r_library. No internet access is required on compute
nodes, no system/user packages are upgraded, and no Midway2 binaries are copied
into the new library.

Exact primary versions:
  susieR 0.16.6; susieRSlidePrior 0.3.0;
  data.table 1.18.6.1; matrixStats 1.5.0.

The susieR source is the archive already shipped with the deployed EM runtime.
The slider source is the clean local susieRSlidePrior checkout at commit
8f99d4afd953cc621fbc4e3123115bfad18f3126. SOURCE_PROVENANCE.json records the
source files/checksums and CRAN download URLs. No scientific functions were
edited. The previous smoke's same frozen worker/cohort/prior and reference
comparisons remain the acceptance check on the actual Midway3 environment.

Build support includes pinned cpp11/cpp11armadillo, gzip-reading dependencies
R.methodsS3/R.oo/R.utils, and RcppGSL/RcppZiggurat rebuilt against the loaded
GSL. This avoids assuming that the module supplies the old libgsl.so.25 ABI.
Other R dependencies are provided by the Midway3 R module and validated on
loading. No incompatible-library symlinks or namespace stubs are used.

After package validation, the setup repeats the previous environment/synthetic
checks and automatically submits the same three full-gene replay tests. Each
uses one CPU, 24G and six hours on caslake under pi-dfreedman, with a maximum of
three concurrent tasks. The frozen 52%/3% starting prior and fitting settings
are unchanged. No EM updates occur. The first batch references are copied
read-only from /project2 into this separate scratch workspace.

Check status from the NEW bundle directory:
  bash status.sh

Diagnostic files: modules.txt, gsl_config.txt, package_logs/*.log,
private_packages.csv, package_sessionInfo.txt, packages.csv, sessionInfo.txt,
data_access.csv, genes.csv, summary_*.csv and genes/<gene>/comparison.csv.
Status includes package build progress and the tail of any setup error log.

If all three genes validate and agree within PIP/count/ELBO tolerances,
status reports OVERALL PASS. Disagreement reports REVIEW. This is a migration
prerequisite, not proof of whole-run speedup or 298-worker availability.

Repeat start.sh does not duplicate a submitted setup. After diagnosing any
setup failure, a fresh --label creates a separate clean environment:
  bash start.sh --label retry2
  bash status.sh --label retry2
Do not manually remove library locks while an installation is running.

For confirmed gene OUT_OF_MEMORY failures only, after the original three
tasks have all finished:
  bash retry_oom.sh
This permits one 48G retry round; completed fits and other failures are skipped.

RCC GSL module: https://docs.rcc.uchicago.edu/software/libraries/
