GTEx NPMLE and unimodal scan: migrate, recover, summarize
Release: 2026-12-09. Missing fits: tol=0.0001, max_iter=100.

The reported run has 36,525 completed gene/method receipts out of 36,526.
The remaining key is unimodal:009531, job 64709961. Accounting reported
REQUEUED after seven seconds and no live jobs. This state was not handled
as a terminal fit failure, so the completion check and eight analyses stayed
pending. A REQUEUED record alone never proves a fit completed.

INSTALL AND RECOVER ON RCC
Upload slider_npmle_unimod_reuse_migration_rcc_2026-12-09.zip to your home:

  cd /project2/mstephens/wdenault/susie_mix
  unzip -n ~/slider_npmle_unimod_reuse_migration_rcc_2026-12-09.zip -d .
  sha256sum -c script/analysis_slider_npmle_unimod_reuse/SHA256SUMS.txt
  NS_MAX_JOBS=300 NS_ANALYSIS_TASKS='1-8%2' bash job/recover_slider_npmle_unimod_reuse.sh start

Run the final line only if every checksum is OK. This is a new runtime
namespace: the archive contains code and launchers, no data or manifests.
Do not use the ordinary new launcher before migration. Do not restart the
old launcher during migration. Recovery runs on a Slurm compute node.

Recovery uses the same project and atomically renames:
  slider_fit_npmle_unimod_reuse100_20261206/
to:
  slider_fit_npmle_unimod_reuse/

It preserves the run ID, numerical settings, frozen priors, all gene RDS
bytes and timestamps, provenance, logs, and SQLite ledger. It backs up the
original manifest and ledger in:
  migration_slider_npmle_unimod_reuse_20261209/

It refuses conflicting destination trees and never merges or deletes fits.
Any existing dated summaries are preserved under that journal's
previous_summary/ directory; new summaries are regenerated at the desired
path. An already-existing summary_slider_npmle_unimod/ stops migration
before the initial rename, rather than overwriting it.

Existing result receipts are checked against their identities, file sizes
and timestamps, as in the existing controller. This does not reread/hash
all 36,525 large saved fit files. A native complete checkpoint lacking a
receipt is read, checked against cached input/prior hashes and every tissue,
and gets a repaired receipt without rewriting or refitting the result.
Invalid existing receipts or foreign unreceipted checkpoints stop recovery.
Incomplete native checkpoints retain their completed tissues for retry.
Extra result files are kept and listed in the migration audit.

The recovery checks Slurm again on RCC, not merely the pasted snapshot.
It preserves accounting evidence and releases an orphan REQUEUED task only
after fresh queue checks and accounting checks exclude a continuing job.
Unknown/active accounting states stop recovery rather than duplicate work.
The rolling scheduler also handles later orphan REQUEUED allocations, after
a 600-second grace period and another queue check, within the three-attempt
limit. Its raw accounting/queue evidence is retained under scheduler/.
The controller retains all completed pairs and runs only missing work.

ROLLING WORK AND SUMMARIES
The controller refills every 60 seconds, up to 300 gene/method jobs total,
with a 1000-job user queue budget, 24 GiB per fit/controller, and automatic
controller handoff after 21 hours. Slurm controls actual running capacity.
With the supplied state, only the unresolved unimodal pair needs attention.
Existing completed fits keep their original tolerances and iteration limits.

Once every pair has a receipt, the completion check runs, then the eight
analyses run with at most two in parallel. The final destination is:
  summary_slider_npmle_unimod/
    fit_provenance.csv
    npmle/                 method summaries and vs_susie1.0/
    unimodal/              method summaries and vs_susie1.0/
    prior_sensitivity/     all six pairs among npmle, unimodal,
                           Smooth iteration 001, and EM iteration 025

A receipt means all tissues were processed with accepted fit/QC statuses.
It does not imply every tissue converged: iteration-cap flags and QC skips
remain visible in fit_audit.csv, provenance, and comparison audits. Older
Smooth/EM scans may be incomplete; pairwise outputs report available matches
and missing/invalid input audits.

PROGRESS
During migration:
  bash job/recover_slider_npmle_unimod_reuse.sh status

After migration / during fitting and analysis:
  bash job/submit_slider_npmle_unimod_reuse.sh status

If that controller stops, inspect failures.json and its job logs before:
  bash job/submit_slider_npmle_unimod_reuse.sh resume

Use the recovery launcher start again for an interrupted migration; do not
manually move directories back or edit the ledger. Recovery journals its
submission and does not blindly submit a duplicate job.

Final success is controller_snapshot.phase = "complete", with:
  36,526 gene tasks complete (18,263 per method)
  1 check complete
  8 analysis tasks complete
  no pending/failed/ambiguous tasks and no live run jobs

Useful files, all relative to the project:
  slider_fit_npmle_unimod_reuse/scheduler/progress.json
  slider_fit_npmle_unimod_reuse/scheduler/failures.json
  slider_fit_npmle_unimod_reuse/missing_genes.csv
  slider_fit_npmle_unimod_reuse/fit_audit.csv
  slider_fit_npmle_unimod_reuse/fit_provenance.csv
  slider_fit_npmle_unimod_reuse/SCAN_COMPLETE.rds
  slider_fit_npmle_unimod_reuse/logs/
  migration_slider_npmle_unimod_reuse_20261209/migration_fits.csv
  migration_slider_npmle_unimod_reuse_20261209/extra_result_files.csv

SCAN_COMPLETE.rds covers fits only; it is not proof that summaries finished.
Each method and each pairwise output has ANALYSIS_COMPLETE.txt after success.
Raw list.files counts can include temporary files and do not prove completion.

RETENTION
No original slider_fit_npmle_unimod files are removed. After migration the
runtime uses its own saved frozen priors and local copied fits; historical
source paths remain audit provenance only. Keep the original tree until the
recovered run and summaries are verified and backed up. Preserve the migration
journal and old code as provenance. Baseline results/, Smooth/EM results,
expression cache, analysis libraries, and GTEx inputs are still required by
comparisons and expression plots; this migration does not replace those.
