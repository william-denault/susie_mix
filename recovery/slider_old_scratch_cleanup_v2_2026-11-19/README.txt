Old slider scratch cleanup v2: iterations 001 through 023 only

Upload clean_slider_old_scratch_001_023_v2.sh to /home/wdenault.
Run it from Midway2, where the old EM's Slurm queue is visible. Keep that EM
finished or user-held during preview and cleanup. The separate informed-prior
EM may continue on Midway2 and the L=1 scan may continue on Midway3. This script
never submits, pauses, releases or cancels jobs.

The original script blocked every slide_* job. Version 2 allows the exact
slide_informed_c_ID and slide_informed_f_ID names only after validating the
separate informed workflow's config.json and stages.csv. Every batch/output
path must stay under results_slide_prior_informed_em. Unknown IDs, legacy
slide_inplace workers, and non-held uniform-prior EM jobs remain blocked.

Preview:
  cd /home/wdenault
  module load R/4.2.0
  bash clean_slider_old_scratch_001_023_v2.sh

Remove the selected obsolete files:
  bash clean_slider_old_scratch_001_023_v2.sh --apply

Exact deletion scope, inside results_slide_prior_em/iteration_001..023:
  recovery/attempts/*.rds             (direct child files only)
  recovery/gene_locks/*.lock          (direct child files only)
  temp_plink/**                       (regular files recursively)

All directories remain, including empty per-gene scratch directories. Files
with other names in the first two folders are retained. Symlinks, junctions,
special objects or mounted subtrees in the cleanup scope cause a refusal.
No other result directories, recovery/parallel files, saved fits, top-level
priors, settings, manifests, batch folders or workflow contents are deleted.
Iteration 000 and iterations 024 onward are excluded. The L=1 experiment,
cached expression, source genotype inputs and informed-prior EM are outside
the deletion scope. The script does not archive obsolete attempts or scratch;
--apply permanently removes their loose files.

Before inventory, the script checks the Midway2 queue and takes the existing
EM controller/preparation locks. Non-held slider jobs cause a refusal except
for the validated separate informed-prior workflow described above.
It uses base R to check the actual state.rds, progress and stage plan, all
18,263 current warm-start entries, any prepared next-batch input, the existence
of their fit/prior files, and committed batch histories. It requires all stages
through iteration 023 committed, warm-start paths outside 001..023, and a
completed iteration 024 (next iteration >=025). Frozen workflow files must
match their manifest. Each existing target iteration must have its matching
online_retirement.json certificate. Retired directories already manually
removed are skipped; missing required restart files cause a refusal.

--apply first saves and reads back a compact prior snapshot and records a
single SQLite inventory under:
  /project2/mstephens/wdenault/susie_mix_archives/slider_scratch_001_023_TIMESTAMP_RANDOM/

The prior snapshot contains grid.csv, prior_history.csv, prior_history_long.csv,
online_latest_priors.csv and iteration_summary.csv. The SQLite manifest records
the selected paths, file sizes/timestamps/inodes and removal progress. This
is not a backup of the removed scratch files. Relevant Slurm jobs and restart
metadata are rechecked at most once per minute during removal, with forced
checks at the start/end. Each file must match the inventory before unlinking.
No recursive directory deletion is used. A final R restart check precedes DONE.

If interrupted, already removed obsolete files stay removed. Rerunning safely
inventories only remaining files, subject to all the same checks; it does not
reset any EM or L=1 progress. Keep the old EM held until cleanup exits. Do not
manually launch historical workers or another cleanup concurrently. A vanished
or changed target causes a stop; it is not automatically forced through.

The count reports removed directory entries, not an exact prediction of group
quota reduction (hard links and retained directories can affect that). This
metadata-intensive operation can take time on GPFS. It does not change L=1
jobs or data, though both runs share filesystem I/O capacity.

Validation is local and synthetic; live RCC preflight is performed when run.
See VALIDATION.txt for details. No production files have been removed locally.
