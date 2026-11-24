Slider file-count cleanup: iterations 000--022 (2026-11-13)

This is a separate maintenance tool, not an EM code update. Upload the ZIP to
/home/wdenault. It never cancels, holds, releases or resumes analysis jobs.

BOUNDARY
All directories are kept, at every depth. Nothing in iteration_023,
iteration_024, iteration_025 or any later iteration is selected. No files in
results/, results_em/, results_slide/, simulations, scripts, job/, or the
susie_mix_2tissue project are changed. Outside old slider iterations, only
registered workflow worker .out/.err logs and gene lock files mapped to
committed iterations 015--022 are eligible. Controller logs are retained.

Old fitted .rds files in iteration_000..022/results/ are eligible. Most should
already be absent from earlier rolling cleanup. Other selected families are
old worker .out/.err logs, old per-gene recovery summaries/attempts, and old
online batch summaries/success receipts/completion receipts/attempt records.
The exact selection is recorded in manifest.sqlite and counted in the plan.
Unrecognized paths are kept. No broad wildcard removal is used.

RESTART PROTECTION
The tool requires the exact controller/engine hashes reported by your RCC
audit and a paused iteration-025 checkpoint with seed/READY.json. It refuses
an unresolved original-workflow error/submission. It reads state.rds and the
current batch input to verify all 18,263 source warm starts and their saved
priors exist and none refers to 000--022. It keeps all frozen inputs, model
and state files, task.json/submission.json registrations and task directories,
all prior histories, batch history/start_history.csv, counts, audit files,
input.rds, commit.rds, settings, manifests, index/pooled RDS and certificates.
These retained metadata are hash-checked before and after maintenance.

This preserves continuation of the current paused EM. Historical per-gene
details are archived: inspecting them or attempting an older restart may
require restoration. The old iterations were already missing retired fits;
this tool does not make those earlier fits available again.

ARCHIVES AND INTERRUPTIONS
Archives/journal live outside the analysis project:
/project2/mstephens/wdenault/susie_mix_archives/slider_cleanup_000_022_2026-11-13
There is one uncompressed tar per selected iteration/workflow group. Each
source file is hashed while copying, every archive member is read back and
checksum-verified, and only then are the loose copies unlinked. Every
directory remains. The retained archives preserve file content, mode,
owner/group IDs and mtime; they are not an ACL/xattr backup or an independent
off-site backup. These are on the same group filesystem, so space must be
available for the archives even though the eventual file count is much lower.

There is no RDS decompression, fitting, recompression or giant-folder packing.
Metadata I/O still takes time. The plan reports the exact logical bytes; review
that amount before apply. Per-iteration progress is printed during archiving,
verification and unlinking. A timeout can be resumed by rerunning apply;
completed groups are reused and partially unlinked groups are reverified.
Never remove these archives/journals or edit the manifest during maintenance.

The original 27-tissue EM must remain stopped/held. The reviewed two-tissue
controller/worker names are allowed only with their exact independent project
working directory and job script. All other active jobs still block cleanup.
It fails closed on a Slurm query failure. It takes the existing controller
lock; it does not modify code or protect against a user deliberately changing
checkpoint files during maintenance. Do not launch another analysis meanwhile.

COMMANDS
cd /home/wdenault &&
unzip slider_cleanup_000_022_rcc_2026-11-13.zip &&
cd /home/wdenault/slider_cleanup_000_022_2026-11-13 &&
sha256sum -c SHA256SUMS &&
bash start.sh plan

Read logs/plan_JOBID.out and logs/plan_JOBID.err. Planning changes no analysis
files. It writes a manifest, hashes and checkpoint reports in the archive
folder. After the plan completes successfully and its scope/size look right:

cd /home/wdenault/slider_cleanup_000_022_2026-11-13 &&
bash start.sh apply

Follow logs/apply_JOBID.out and .err. A successful run creates COMPLETE.json
in the archive folder and prints 'current_restart_verified' in that record.
Wait for the quota report's usual refresh before checking quota. This tool
does NOT clear the two-tissue quota error or reset its exhausted worker
attempts; that is a separate checkpoint recovery once storage is available.

STATUS / INSPECTION
python3 /home/wdenault/slider_cleanup_000_022_2026-11-13/cleanup.py status
tar -tf /project2/mstephens/wdenault/susie_mix_archives/slider_cleanup_000_022_2026-11-13/iteration_000.tar | head

Tar members are relative to the original susie_mix project root. To inspect
historical data, extract a chosen archive into a new empty directory (not
over the live project). Do not blindly unpack archives into a running analysis.

LOCAL VALIDATION
See VALIDATION.txt for the tests actually run. The bundle has not been
executed on RCC by the assistant; the plan performs live RCC checks.
