# Optional private archive of retired Slider EM rounds

The reviewed RCC inventory lists **2,003,089 files, 5,006,030,269 bytes
(4.66 GiB)** under `results_slide_prior_em/iteration_000` through
`iteration_024`. All 25 direct `results/` folders were empty. The main
pressure comes from file count. These archives preserve the original trees
and therefore do **not** release inodes or disk space. Keep enough private
space for the snapshots. Exclude them from automatic laptop synchronization.
Round 006 includes approximately 394 MB of PLINK temporary files. Treat
every archive as potentially containing sensitive donor data.

Run from the original project root **only while these rounds are idle**.
Python 3.6+ and its standard library suffice. First submit the pilot,
which archives round 024 (73,611 files in the inventory).

```bash
bash job/maintenance/archive_online.sh pilot
ls -lh archive/em/online_history/logs/
# After the job has finished
cat archive/em/online_history/iteration_024/verified.json
(cd archive/em/online_history/iteration_024 && sha256sum -c iteration_024.tar.gz.sha256)
```

After checking the pilot, submit all 25 rounds in order.

```bash
bash job/maintenance/archive_online.sh full
```

Each invocation submits one 12-hour, single-CPU job with 4 GiB on caslake.
Set `ARCHIVE_ACCOUNT` to override `pi-dfreedman`. A singleton dependency
serializes submissions by this user under the same job name. No job array
or parallel file walk is used. If a job reaches its time limit, resubmit
`full` once it stops. Completed round directories are reused after checking
the receipt, current ledger entry and compressed file checksum. Resume does
not re-read every original file. A hidden staging directory from an interrupted
job is never accepted as a verified snapshot.

Each round gets a separate directory under `archive/em/online_history/`.
The tar stores project-relative paths, all regular files including hidden
entries and metadata, empty directories, Unix modes, numeric ownership and
modification times. The Python tar writer does not capture filesystem ACLs,
extended attributes or hard-link relationships. The tool rejects links and
special files. It fails closed on an unrecognized or active ledger entry,
missing or nonempty results, nonempty fit directories, a source change
detected during verification, or a conflicting published directory.

Before publication the reader independently walks the round again, checks
the tar member list, types and metadata, compares uncompressed content
byte for byte, reads the gzip trailer and checks the compressed SHA-256.
Each directory contains `iteration_NNN.tar.gz`, its `.sha256` file and
`verified.json`. The tool never moves or deletes existing inputs. Rounds
025 and 026, later rounds and project-level histories are outside its scope.
Keep the separate project-level metadata snapshot for replay and provenance.

To test the tool on a small synthetic fixture without touching any EM files,
run `python3 job/maintenance/test_archive_online.py`.
