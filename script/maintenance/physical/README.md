# Physical cleanup for the existing RCC project

Use this release after applying the navigation layout from rcc_update_segdup.zip. Keep the original reports under inventory, the deployed study scripts and the current simulation and enrichment inputs. Run from the original project root. The tools use Linux and Python 3.6+ with its standard library. They never submit jobs.

## Working cleanup, recommended

```bash
cd /project2/mstephens/wdenault/susie_mix
unzip -n rcc_cleanup.zip
sha256sum --quiet -c script/maintenance/physical/SHA256SUMS &&
python3 -B script/maintenance/physical/cleanup.py plan --logs
```

The preview only writes under `inventory/physical/`. It creates and restores a disposable fixture on the same filesystem. It scans the indexed scripts and the new deployment directories, checks the two released studies, verifies the simulation plans and compares the original baseline and MIX 017/018 filenames to the round 018 manifest. It does not read the fitted gene objects. The optional `--logs` adds the historical job log families in routes.py. Omit it to restrict cleanup to loose root files.

Open the printed `cleanup_review.zip`. Inspect `decisions.csv` for protected paths, `moves.csv` for physical destinations, `navigation.csv` for existing links to be replaced and `path_references.csv` for hardcoded paths. The report contains private paths and hashes. It contains no donor data or source snippets. Keep the uncompressed report directory intact. The old file `inventory/rcc/review.zip` remains separate.

When the project is idle, use the exact **apply** command printed by the preview. Replace PLAN_ID below with its printed timestamp. No other user or process should write into this project during a move. Pause automated synchronization, interactive R writers and jobs using this project. The scheduler check covers the current account's detectable jobs, including pending jobs. It cannot see all collaborating users, remote processes or open editors.

```bash
python3 -B script/maintenance/physical/cleanup.py apply PLAN_ID --check-studies
python3 -B script/maintenance/physical/cleanup.py verify
```

The recommended flag runs `bash rcc_segdup/studies.sh preflight` before and after the move. A preflight failure before a move stops the operation. A post-move failure initiates a rollback. These checks use the RCC modules and study environments and do not run the analyses. The script rechecks file identities and references before moving anything. Never remove a conflicting destination just to pass the check.

The working cleanup physically files recognized ZIPs, loose logs, Rplots.pdf and reviewed loose R scripts that have no detected callers or script-location dependency. Referenced paths and unverified scripts stay in place. An existing navigation link at the exact destination becomes the physical file. Other known links are redirected. The old scripts are backed up in `loose_sources.zip` on RCC. Execute moved scripts from the project root using their new names. For instance, look up a previous name with

```bash
python3 -B script/maintenance/physical/cleanup.py where 'kernel_attempt.R'
```

Working cleanup leaves analysis and workhorse directories, Slurm launchers, frozen priors, all original `results/GENE.rds` paths, complete EM runs, shared libraries, and the deployment directories in place. The 298 generated scan launchers write to the original baseline paths. The saved uniform simulation plan contains absolute library paths. The working cleanup keeps the usual production commands valid, including `bash rcc_segdup/studies.sh preflight`. No analysis code, scheduler payload, RDS plan, receipt, prior, or original checksum is rewritten. Static references cannot rule out dynamically generated paths, saved state or external callers. Before replaying a historical command that needs the exact previous tree, restore the original names.

## Rollback and recovery

```bash
python3 -B script/maintenance/physical/cleanup.py status
python3 -B script/maintenance/physical/cleanup.py undo
```

Undo reverses the most recent applied stage. For an interrupted operation with a pending transaction, run `python3 -B script/maintenance/physical/cleanup.py recover`. The journal, manifest, inventory and original scripts must stay in place. The tool checks file identity and refuses to overwrite a new or modified file. If a path was reused or an inode changed, preserve both versions and inspect the report before proceeding. Do not run restore and analysis jobs concurrently. Keep the same RCC mount and login node if possible. Newly created empty destination directories and the private audit reports remain for provenance.

## Optional idle storage only

Skip this stage while running analyses. For a compact, inactive project root there is a separate `plan-park` command. It includes the remaining known top-level files, even referenced files, and **renames whole deployment directories** within the same filesystem. It preserves the internal structure of the scans and updates known navigation links. It requires Linux no-replace directory renames. A filesystem without that feature can still use the working cleanup. The original baseline stays in results. Unrecognized files remain untouched. This operation neither deletes old fits nor frees storage.

```bash
python3 -B script/maintenance/physical/cleanup.py plan-park
# Review the new report and use the separate park command with its own ID.
python3 -B script/maintenance/physical/cleanup.py park PLAN_ID
```

While parked, scripts relying on absolute paths, original working directories or saved manifests must not run. Before launching jobs, running maintenance or resuming a study, restore the working paths.

```bash
python3 -B script/maintenance/physical/cleanup.py work &&
bash rcc_segdup/studies.sh preflight
```

The work command reverses parking only. If a working cleanup preceded parking, use undo once more for exact original loose filenames. Never run the old layout installer while either stage is active. A complete backup is separate from these operations. The tools retain all original file contents, but cannot recover a filesystem failure.

## Tests

Run `python3 -B -m unittest discover -s script/maintenance/physical` from the project root. Tests build temporary examples. They cover interrupted transitions, conflicting paths, active job detection, hashes, changed references, preflight failures, and restoring both stages. Linux uses real symbolic links. The Windows test suite emulates symbolic links. The production entry point is Linux-only.
