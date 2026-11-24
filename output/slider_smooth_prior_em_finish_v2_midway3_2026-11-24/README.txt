Smooth-prior slider EM: finish pass 001, rho=.3 in 002, fixed prior in 003
2026-11-24

Version 2: validate byte-changed committed receipts without changing old updates.
This adds finish_v2_2026-11-24 and leaves the first finishing adapter intact.

The follow-up failure was "Consumed receipt changed: 001:014932" (SPNS2).
User diagnostics: only that receipt changed within update_000076; the current
fit matches its receipt, the cache is unchanged, and the aggregate posterior
counts match the recorded update EXACTLY (maximum difference 0). The receipt
timestamp is about 144 seconds later than the update. This is consistent with a
late receipt rewrite; those checks alone do not prove what caused the rewrite.

New startup audit:
  * Check every committed receipt against its recorded checksum.
  * For each batch with changed receipts, sum all current posterior counts and
    require EXACT equality to the committed aggregate. No tolerance relaxation.
  * Validate each changed receipt's current fit with the native R validator,
    including input/cache/prior/numerical identities, posterior counts and audit.
  * Save copied receipts, validation reports, a batch certificate and checksum
    aliases under finish_v2_2026-11-24/receipt_audit. Historical update JSON files
    and committed receipt files are never edited by this audit.
  * Replay accepts a changed checksum only with this matching certificate.
    Changed counts, invalid fits, changed inputs or missing evidence still stop.
  * New workers publish completion receipts atomically without overwriting an
    existing receipt. A duplicate with identical science but a new job/time
    leaves the original bytes unchanged; differing scientific content stops.

Then the isolated gene-262 repair and the requested pass schedule run as below.
It is safe to rerun start.sh; no second controller is created while this version
is active. Use this version's launchers after installation.

Upload slider_smooth_prior_em_finish_v2_midway3_rcc_2026-11-24.zip, then on Midway3:

cd /home/wdenault &&
unzip -o slider_smooth_prior_em_finish_v2_midway3_rcc_2026-11-24.zip &&
cd slider_smooth_prior_em_finish_v2_midway3_2026-11-24 &&
bash start.sh && bash status.sh

Results stay in:
/project2/mstephens/wdenault/susie_mix/results_slide_prior_smooth_em_2026-11-19

This is an adapter for the installed 2026-11-23 inner100 bundle. It requires that
bundle and the existing continuous adapter to remain intact. It adds a separate
finish_v2_2026-11-24 directory. It does not reinstall packages, change cached inputs,
or replace the original R worker engine. It verifies all predecessor identities.

Schedule:
  000: completed fits and updates retained.
  001: resume remaining genes, retaining existing fits/priors and rho=.8.
  002: start after all 000/001 counts have been consumed; update with rho=.3.
  003: start after all 002 counts have been consumed; every gene uses exactly the
       final prior from 002. No counts from 003 update the prior.

Learning updates use groups of 300 completions, with a smaller final group at
each phase boundary. The sufficient-statistic recursion is unchanged:
S_new=(1-rho)*S_old + rho*(sum posterior counts / completed genes), followed by
normalization within tissue. The same S is carried through the rho transition.
Workers refill every 60 seconds up to 300 running/pending tasks within the phase;
Slurm allocation/limits still determine how many actually run. At phase ends,
the remaining workers must finish before the next phase can begin.

All new fits use actual susieRSlidePrior::susie, L=10, max_iter=100, tol=.001,
estimated variances, the same QC/cache and a previous-pass gene warm start.
Existing numerical bindings remain unchanged. A fit that reaches 100 without
convergence remains labelled iteration_cap and contributes valid posterior counts.
The final pass retains these flags; it is not a guarantee of convergence.

pi-dfreedman / caslake, one CPU, 24G workers and 48G retries. The controller uses
8G (previously 4G) to provide space for saved-fit validation and final reporting.
No worker is cancelled or requeued. Only exactly registered predecessor
controllers are replaced, if any are still present. Unrelated jobs are untouched.

Reported failure:
  Completed fit or cached expression changed: 001:000262
User diagnostics established that expression cache and receipt cache hash agree,
the fit hash differs, and its counts have not been used (current update 90).
The exact cause of that file change is not established by these diagnostics.

Targeted repair, performed automatically on a compute node before refilling:
  * Independently recheck cache, bound prior, controls and update history.
  * Require no active worker for gene 262 and no prior update using its receipt.
  * Preserve the original receipt and RDS under finish_v2_2026-11-24/repair_gene_000262.
  * Read the RDS without fitting. Check completeness, all frozen identities,
    numerical settings, per-tissue statuses, sample/SNP identities, posterior
    counts and fit diagnostics against the original receipt.
  * If equivalent: retain the RDS and update only its unconsumed receipt hash,
    with a repair audit; counts and previous EM updates are unchanged.
  * Otherwise: quarantine that gene's fit and receipt, retaining all evidence;
    refit only this gene with its original bound prior/controls and previous-pass
    warm start. Give that isolated task a fresh 24G/48G attempt budget.
  * Infrastructure errors stop rather than silently discarding/reclassifying fits.
  * This gene-262 repair never edits a consumed receipt. The separate audit above
    handles equivalent committed receipts; changed scientific counts or cache
    data are never automatically accepted or rolled back.

An empty queue was a controller error, not depleted SU. The root PAUSED.json is
the permanent fence for the original pre-continuous scheduler; it is retained.
Use this bundle's status.sh and resume.sh from now on. Older launchers do not
understand the rho=.3 journal or the frozen final pass.

Commands after installation:
  bash status.sh    # phase, counts, errors, repair result, live workers
  bash resume.sh    # explicitly resume after inspecting an error; no reset
  bash pause.sh     # stop refilling; let current gene jobs finish

Startup revalidates saved fit hashes and may take time. startup.json reports
VALIDATING_SAVED_PROGRESS with the validated count every 250 genes, then
SAVED_PROGRESS_VALIDATED. The old heartbeat may remain visible during this check.

Final products:
  final_priors.csv                         normalized 17-point priors by tissue
  finish_v2_2026-11-24/FROZEN_PRIOR.json       frozen prior hash and learned stage
  iteration_003/priors.csv                 the identical prior used by every gene
  iteration_003/results/gene_NNNNNN.rds    final per-gene fits across tissues
  iteration_003/completed/gene_NNNNNN.json fit controls and convergence audit
  iteration_003/final_results_manifest.csv gene paths, hashes and cap counts
  iteration_003/final_fit_diagnostics.csv  convergence/cap/QC counts per tissue
  DONE.json                               only after all four passes complete

Root prior_history.csv and latest_priors.csv stay compatible with existing plots.
Learning history ends at the last 002 update. The 003 prior_history.csv has one
fixed_final entry per tissue, rho=0, referring to that same final stage.

Restart safety: original update files and receipts remain byte-identical except
the explicitly validated unconsumed repair above. A transition snapshot pins the
old journal. Subsequent journal replay validates the recorded rho and enforces
phase order. A commit survives a controller interruption and cannot be counted
twice. A prior frozen for 003 cannot be changed on resume.

The installer refuses to switch if pass 002/003 already has submitted, bound or
saved work. It leaves those jobs/files alone rather than mixing schedules.

Local tests are shipped in tests/. Native R validation uses a synthetic cached
fixture available in the development repository. Slurm submission and accounting
are simulated locally; the real-cluster repair outcome is reported after start.
