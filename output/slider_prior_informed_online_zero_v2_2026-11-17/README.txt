Switch the informed-prior run to online EM from iteration 000
===========================================================

Upload slider_prior_informed_online_zero_v2_rcc_2026-11-17.zip, then:
  cd /home/wdenault
  unzip slider_prior_informed_online_zero_v2_rcc_2026-11-17.zip
  cd slider_prior_informed_online_zero_v2_2026-11-17
  bash start.sh

V2 corrects the preflight check that mistook iteration_summary.csv for an
iteration directory. The reported v1 failure happened before cancellation or
archiving. No cleanup or manual job cancellation is needed before running V2.
The online EM runtime is byte-identical to v1; only the installer check changes.

start.sh STOPS the running and pending jobs belonging to this informed-prior
initialization. Completed files are preserved; work in unfinished tissue fits
can be lost when their jobs stop. It does not cancel/release the other held EM
or unrelated jobs. It checks code/cohort hashes and refuses migration if any
prior update has already committed, an error is unresolved, or a submission
is ambiguous. Run only this new launcher for the changed workflow.

Old output is archived under:
  results_slide_prior_informed_em/archive/fixed_initialization_online_zero_2026-11-17/
Old runtime, jobs, logs, state and original package library are archived under:
  workflows/slider_prior_informed_fixed_archive_online_zero_2026-11-17/
Migration journal:
  workflows/slider_prior_informed_migration_online_zero_2026-11-17/
Archives remain in the same susie_mix project. No saved results are deleted.
The old home-directory upload bundles are not edited.

NEW SCHEDULE
Same frozen 18,263 genes/tissues, fitting settings, model likelihood, L=10,
17-point grid, package versions, QC, posterior count calculation and numerical
convergence requirements. Starting probability is 0.52 at delta=0 and 0.03 at
each of the other 16 points. No fitted prior from the uniform experiment is used.

All ten scans 000..009 are online, with 61 balanced batches (24 of 300 genes,
37 of 299) per scan. Rho=0.8 from the FIRST batch, 610 updates total. Each scan
uses a recorded seeded shuffle of the entire cohort, independent of which
initialization workers finished quickly. The first update waits only for that
random first batch, not for the entire cohort.

For the first batch, estimate each tissue's active-count scale c_t from its
posterior counts divided by the number of batch genes. Initialize S0_t=c_t*q0_t,
then S1=0.2*S0+0.8*batch_counts/batch_n and normalize. Thus, when counts have
positive mass, q1=0.2*q0+0.8*normalized_batch_counts. The initial scale is saved
as batches/batch_001/initial_counts_per_gene.rds. A tissue with zero counts keeps
its previous prior. Later batches use the usual running-count update at rho=0.8.
No prior floor or pseudocount is added.

Certified archived fits for genes in the first batch can be reused exactly,
since their prior is still 52%/3%. Archived fits for other genes are only warm
starts: those genes must be fitted again under their assigned batch prior.
Genes without an archived fit start cold with the frozen tissue cohort. This
does not select the fastest completed genes for the first update. Once a gene
has a new result, later scans warm-start from that result as in the old EM.

SCHEDULING
Uses the existing uniform/online workflow's checksummed receipts, ownership,
three-attempt limit, no-duplicate assignment checks, atomic batch commits and
user-wide queue accounting. A resident Slurm controller checks every 60 seconds
and adds eligible unfinished genes from the current batch up to the worker cap
and available user slots. It queues one afterany successor per allocation and
rotates after 22 hours within its 23-hour walltime; no new controller is needed
for each normal poll. Status separates running and pending workers.

298 is a CAP, not a promise of 298 simultaneous running jobs. The 300-job user
budget includes current/pending controllers and other jobs, including held jobs.
Slurm QoS/resource limits still apply (recent snapshots show about 100 running
allocations). A strict 300-gene minibatch also has a barrier: the next batch uses
the newly committed prior, so workers finishing early cannot run the next batch
while stragglers remain. Polling cannot remove that mathematical dependency.
This change starts prior learning sooner; it does not by itself accelerate a
single cold gene fit or guarantee a faster full scan.

PROGRESS
  bash /home/wdenault/slider_prior_informed_online_zero_v2_2026-11-17/status.sh
  tail -n 40 /project2/mstephens/wdenault/susie_mix/workflows/slider_prior_informed_em/logs/control_*.out

Output root is still results_slide_prior_informed_em, one iteration folder per
scan, with all gene results and histories retained. Existing plotting code can
use iteration_000 now. The last batch is 61, not the old plot's hard-coded 9.

INTERRUPTED INSTALL / RESTART
Rerunning start.sh recovers journaled archive/copy operations and does not submit
a duplicate when this workflow already has jobs. If a previous controller was
submitted but has vanished, inspect its logs; resume.sh explicitly allows a new
controller. ERROR.json and ambiguous submission markers still require diagnosis.
Never rerun the old 2026-11-16 launcher after this migration.
