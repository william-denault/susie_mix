One permanent home for NPMLE/unimodal work
Release: 2026-12-09 Linux destination check fix; includes the SQLite compatibility fix.

DESTINATION
  slider_fit_npmle_unimod/
    current/                  latest scan, receipts, logs and rolling scheduler
    summaries/                both method summaries and all six comparisons
    archive/initial_scan/     ALL original folder contents, preserved
    archive/previous_summaries/  any existing older summaries
    maintenance/consolidation_20261209/  move journal, backups and audits
    runtime/                  the frozen code for this run
    run.sh                    the only public launcher

The existing top-level folder stays in place. Its original scan entries move
inside archive/initial_scan/. The latest dated folder
slider_fit_npmle_unimod_reuse100_20261206 moves into current/. Every existing
result is kept, including extra/temporary files and original partial fits.
Nothing is deduplicated or deleted. An archive on the same filesystem is not
an independent backup; this release reorganizes and verifies existing storage.

INSTALL LINUX DIRECTORY-CHECK FIX AND RESUME ON RCC
Job 64825015 passed the SQLite backup, then stopped at the directory link check
before archiving or moving any fits. On Linux Sys.readlink() returns NA for a
nonexistent destination; the prior nzchar() guard incorrectly treated that as
a link. This fix rejects actual link targets and allows the absent current/
directory. Existing source/destination checks and refusal to overwrite remain.
The previous SQLite backup compatibility fix is included unchanged.

Upload slider_npmle_unimod_single_home_linux_fix_rcc_2026-12-09.zip to RCC home:

  cd /project2/mstephens/wdenault/susie_mix
  unzip -o ~/slider_npmle_unimod_single_home_linux_fix_rcc_2026-12-09.zip -d .
  sha256sum -c slider_fit_npmle_unimod/runtime/SHA256SUMS.txt && \
    NS_MAX_JOBS=300 NS_ANALYSIS_TASKS='1-8%2' bash slider_fit_npmle_unimod/run.sh resume

Use -o to replace the installed runtime files. This ZIP contains only code,
documentation and the launcher: no fits, receipts, manifests, databases, or
migration journals. Failed attempts and their backups remain for inspection;
resume starts a new journaled attempt after checking the previous Slurm
allocation has ended. Do not delete any folder or create current/ manually.

This fix is for the reported pre-migration failure (current/ absent). Do not
install changed runtime code into an already-consolidated frozen run. A short
slider_fit_npmle_unimod_reuse directory is a different migration state and is
still refused rather than merged.

ONE LAUNCHER
  bash slider_fit_npmle_unimod/run.sh status
  bash slider_fit_npmle_unimod/run.sh resume
  bash slider_fit_npmle_unimod/run.sh pause

Use status during consolidation, fitting and summary generation. It routes to
the appropriate status automatically. Resume continues an interrupted move
from its journal, or resumes the rolling controller after consolidation.
Pause is for the rolling stage; it does not cancel submitted fit jobs.
Do not use old launchers while consolidating or after switching to this home.

PRESERVATION AND RECOVERY
The compute-node recovery job checks fresh Slurm queue/accounting records and
holds scheduler locks. Any live original or latest scan job prevents moving
its files. It backs up the latest manifest and SQLite ledger before changes.
The original scan inventory (names, sizes, timestamps) is journaled, then each
entry moves into the initial_scan archive. Interrupted entry moves resume from
that plan. Every archived file's name/size/timestamp must still match. No large
original results are recopied; same-filesystem renames preserve their bytes.
The latest dated directory is then renamed to current/ atomically.

The run ID, priors, model settings, cached-input proof, completed result bytes
and timestamps, and historical provenance stay intact. The active manifest's
output/summary/code paths are updated. Owned frozen priors allow resume without
reopening the original archived scan or mutable bootstrap files. Historical
source paths in receipts remain a record of their locations at import time;
initial_archive_inventory.csv maps those original relative paths into archive.

Completed receipts are validated against identities and result size/timestamp,
as in the existing scan. This is not a full reread/hash of all large results.
A complete native checkpoint missing its receipt is deeply validated, including
input/prior checksums and all tissues, then gets a receipt without refitting.
An incomplete native checkpoint keeps completed tissues and resumes only what
is unfinished. Invalid existing receipts or foreign unreceipted fits stop the
recovery for inspection, preserving files. Extra files remain and are audited.

Reported state before consolidation:
  NPMLE: 18,263 completion receipts; unimodal: 18,262.
  Remaining task: unimodal:009531; Slurm job 64709961 was REQUEUED.
  36,525 of 36,526 gene/method tasks complete; check + 8 analyses pending.
The recovery rechecks the live RCC state rather than trusting this snapshot.
A missing/unfinished requeued task is retried only after two fresh queue checks,
accounting excluding active/unknown allocations, and the visibility grace.
The rolling scheduler applies the same protection to later orphan requeues.

NUMERICAL WORK AND AUTOMATIC ANALYSES
Completed fits keep their original settings. Only missing work uses tol=0.0001,
max_iter=100, with the same fixed priors and cold-start fitting policy. Existing
valid tissues within a native partial checkpoint are retained. No genome-wide
refit is requested. Rolling limit: 300 fit jobs across both methods, 60-second
refill, 1000 total user-job budget, 24 GiB per fit/controller, controller handoff
after 21 hours. Actual running capacity is determined by Slurm.

Once all 36,526 pairs are complete, the gate runs, followed by eight analysis
tasks (two in parallel): NPMLE and unimodal method summaries plus all six pairs
among NPMLE, unimodal, Smooth iteration 001 and EM iteration 025. Outputs:
  summaries/npmle/                 includes vs_susie1.0/
  summaries/unimodal/              includes vs_susie1.0/
  summaries/prior_sensitivity/     six comparison directories
  summaries/fit_provenance.csv
Previously generated dated or root-level NPMLE/unimodal summaries are archived
and regenerated because their checkpoints embed old paths.

FINAL SUCCESS
Status reports controller_snapshot.phase = complete, with 36,526 gene tasks,
one check and eight analysis tasks complete, no failed/ambiguous/pending tasks.
current/SCAN_COMPLETE.rds certifies fit completion only; the controller phase
and each analysis ANALYSIS_COMPLETE.txt certify summary/comparison completion.
Iteration-cap flags and QC skips remain visible in fit_audit.csv. Older Smooth
or EM results may be incomplete: inspect comparison input/audit tables.

Useful paths inside the permanent home:
  current/scheduler/progress.json and failures.json
  current/logs/
  current/missing_genes.csv, fit_audit.csv and fit_provenance.csv
  maintenance/consolidation_20261209/attempts/<token>/recovery_<jobid>.out/.err
  maintenance/consolidation_20261209/initial_archive_inventory.csv
  maintenance/consolidation_20261209/migration_fits.csv and extra_result_files.csv

RETAIN
Keep the archive, maintenance journal and runtime with the active results.
There is no separate dated folder to remove after its successful rename.
Other project work such as baseline results/, Smooth/EM results, expression
cache, GTEx data and installed analysis libraries stays at its existing paths;
the comparisons still need those inputs. Historical job/script files and ZIPs
are left untouched in the project's existing job/, script/ and output/ folders.
