Cached-expression PLINK memory repair, Midway3, 2026-11-18

Run ONLY the smoke test first:
  cd /home/wdenault
  unzip -o slider_initialization_memory_fix_midway3_rcc_2026-11-18.zip
  cd slider_initialization_memory_fix_midway3_2026-11-18
  bash start.sh
  bash status.sh

Cause supported by the supplied logs:
Every original gene exhausted three attempts; the two inspected PLINK logs
report "Out of memory" with --memory 4000. Slurm memory increased on retries,
but PLINK's own workspace did not. This repair removes that fixed 4000 MiB
limit and explicitly ties the workspace to the job allocation:
  attempt 1: 24 GiB Slurm, 18432 MiB (18 GiB) PLINK
  attempt 2: 48 GiB Slurm, 36864 MiB (36 GiB) PLINK
The remaining quarter is available to R and other PLINK allocations. The
PLINK 'require' modifier prevents silently falling back to a smaller workspace.
The smoke test must establish whether these allocations suffice on real data.
https://www.cog-genomics.org/plink/2.0/other#memory

Original scan/cache, read-only:
  /project2/mstephens/wdenault/susie_mix/initialization_attempt
Repair workspace:
  /project2/mstephens/wdenault/susie_mix/initialization_attempt/repair_memory_2026-11-18

The repair preserves all original outputs, failure logs, and old empty exports.
No jobs are cancelled/requeued. Cached per-gene counts, sample IDs, covariates,
library-size totals, annotations and the original gene manifest are reused.
There is no expression setup/reload function in the repaired worker. A small
preparation job validates the cache, hashes it without copying the large files,
then launches the three-gene scheduler. Source file identities are recorded;
each gene checks its cached input before and after fitting. Changing the cache
or genotype inputs invalidates reuse rather than silently mixing datasets.

All scientific settings remain the same: original genotype/phenotype QC,
uniform 17-point slider prior, fixed sigma2=var(y), V=0.2*var(y), additive-p
and uniform-slider-BF lead selection, no association significance filtering.
The numerical scan_core.R and plotting helper are byte-identical to the
original bundle. The likelihood helper/exporter are byte-identical to the
likelihood extension. The changed engine only redirects cache reads and
controls/records PLINK resources and diagnostics.

Smoke selection:
The first two annotation/expression-ready genes (the first two failed examples
in the supplied run), plus a ready chromosome-6 gene nearest 32 Mb if present;
otherwise the next ready gene. Exact names/indices are printed in status and
saved in inputs/smoke_genes.csv. All tissues are processed for each gene.
Only these three genes may be submitted during smoke, with at most one retry
per gene. Preparation is 8G; controller 4G; report 16G; workers 24G/48G. All
jobs use one CPU, account pi-dfreedman, partition caslake. Workers/report have
six-hour limits, controller 23 hours; checks occur every 60 seconds.

Pass requires:
  - All three genes have validated completion receipts.
  - Each gene has at least one tissue with real, finite association estimates,
    at least 50 samples and at least one SNP tested.
  - Both lead selections are present and the posterior/likelihood checks pass.
  - The exported 17-column likelihood matrices contain usable rows.
Normal per-tissue QC skips are retained and reported. A zero-row report never
creates a successful marker. SMOKE_PASS.json is written only after a validated,
checksummed report is published. See reports/smoke/gene_validation.csv,
reports/smoke/summary/ and reports/smoke/likelihoods/ for results.

IMPORTANT: start.sh never launches the full scan, even after a successful test.
Review status and the smoke report first. Only then, a separate explicit command:
  bash launch_full.sh
This refuses to submit until the three-gene PASS and its output hashes verify.
The 18,263-gene run then reuses the three successful test fits and the original
expression cache. It polls every 60 seconds, caps its own queued/running gene
tasks at 998 and counts all user jobs against a 1000-slot budget. Slurm decides
how many can run simultaneously. At five exhausted gene failures, the full
controller stops new submissions for inspection; already submitted workers are
left alone. Other failures are reported explicitly, not silently counted as
successful fits. No full restart is performed by this local delivery.

The full run automatically generates the same six-column summary, original
plots, and per-tissue add/slider likelihood matrices under reports/full/.
The final marker includes valid-row and failed-gene counts. If any genes failed,
the report is partial; unavailable records remain visible in the audit.

Full-run output examples:
  repair_memory_2026-11-18/reports/full/summary/lead_snps_all.rds
  repair_memory_2026-11-18/reports/full/summary/lead_snps_details.rds
  repair_memory_2026-11-18/reports/full/likelihoods/tissue_index.csv

RStudio, after smoke finishes (replace smoke with full for the full run):
  results <- '/project2/mstephens/wdenault/susie_mix/initialization_attempt/repair_memory_2026-11-18/reports/smoke/likelihoods'
  source(file.path(results, 'likelihood_helpers.R'))
  index <- read.csv(file.path(results, 'tissue_index.csv'))
  tissue <- index$tissue[1]
  add <- read_slider_likelihoods(results, tissue, 'add', p_cutoff=1e-6)
  slider <- read_slider_likelihoods(results, tissue, 'slider', p_cutoff=1e-6)
  add$log_L
  add$row_metadata
Use p_cutoff=NULL for all available rows. Each selected SNP is filtered on its
own additive p-value. These helpers do not change saved outputs or refit genes.

Recovery:
start.sh is repeatable and does not duplicate an active orchestrator. status.sh
prints phase, selected genes, PASS/errors and recent worker diagnostics. Use
resume.sh after inspecting errors if an orchestration job failed. Unknown or
ambiguous sbatch acknowledgements are reconciled rather than blindly replayed.
Two failed attempts are never reset automatically. A further code/resource fix
is needed if the smoke genes exhaust both attempts; do not launch the full run.

Diagnostics per gene include resources.csv, plink.out, plink.err, retained
plink.log and errors/gene_*_attempt_*.json. For actual Slurm peak memory, run
sacct with the array IDs printed by start/status, including the .batch steps.
Tests use mocked Slurm and synthetic genotypes locally; real GTEx/PLINK memory
sufficiency is deliberately checked by the three-gene RCC smoke test.
