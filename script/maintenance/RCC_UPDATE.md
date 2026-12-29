# RCC layout and analysis update

Start in the existing RCC checkout at `/project2/mstephens/wdenault/susie_mix`. Leave the reviewed file `inventory/rcc/review.zip` in place. No need to run the original inventory again. The layout, archive and two analysis jobs are independent. Use the combined file once.

```bash
cd /project2/mstephens/wdenault/susie_mix
unzip -n rcc_update.zip
sha256sum --quiet -c rcc_layout/SHA256SUMS &&
python3 rcc_layout/manage.py plan
```

The plan reads the review, ledger, current directory entries and the selected round's batch records. It writes a new `inventory/layout_*/layout.csv` and a flat baseline index. File sizes in that index stay blank to avoid a remote metadata call per gene. Check the online round message and any conflicts. No full dependency traversal occurs. A checksum failure can mean a previous release is already extracted. Inspect the named sources before proceeding.

## Navigation

```bash
python3 rcc_layout/manage.py apply
```

This creates real topic folders and relative links to the physical sources. No scripts, results or original jobs are moved, replaced or deleted. A repeated plan checks existing links. Local and RCC launchers can differ, so use the original command paths and preserve the RCC code. Exclude private outputs, archive trees and symlinks when synchronizing. Do not follow directory links in recursive copies.

| Area | What to use |
|---|---|
| `results/susie_1_0` | Index of the original additive fits in `results/GENE.rds`. |
| `results/susie_mix/iteration_018` | Weighted MIX scan. Retain 017 for warm starts. |
| `results/slider_npmle`, `results/slider_unimodal` | Deployed iteration 001 and shared fit audit. Preserve the original source runs. |
| `results/slider_smooth_uniform` | Smooth 001 with documented exclusions. Retain 000 and the external cache. |
| `results/slider_em_last` | A round is linked only when the ledger, gene names and batch records agree. The review supports 025. The 600 results in 026 remain separate. Inspect the fit audit before publication. |
| `archive/em`, `job/em` | Prior runs and original deployments. The links are navigation aids. Snapshots are separate copies. |
| `simulation`, `summary`, `enrichment`, `plot` | Output areas. The old 600-file benchmark uses `simulation results` on RCC. The layout maps that spelling to `simulation/main/n500`. |
| `script`, `job` | Analysis subfolders and launcher groups mirror the laptop. Keep the deployment path and launcher together. Root R scripts are grouped by topic. |

Reapply after new outputs appear to index the matched simulation. The plan reports missing optional local-only paths. Read the scan registry and EM guide in this release before retiring any run. A partially populated round, extra result files or a large logical size cannot establish which files may be removed.

## Updated analyses

The pilot command checks both studies and then submits their pilots. Use `preflight` in place of `pilot` to check inputs alone. This setup assumes the previous GTEx deployments, original frozen R environments, PLINK, verified enrichment tracks, historical simulation plans and the original helper scripts from the reviewed RCC project.

```bash
bash rcc_layout/studies.sh pilot
```

Look for the simulation report and the enrichment pilot pass message. Inspect the latest job logs and wait for those jobs to finish.

```bash
squeue -u "$USER"
tail -n 15 output/slider_small_delta/paired_snp_pilot/report_*.log
tail -n 15 enrichment/comparison/mix18/logs/mx18pilot_*.log
```

After both pilots pass, the next command submits the full arrays. Leave the release and inputs unchanged while jobs run. The default simulation concurrency is 16 and the enrichment concurrency is 6. The earlier coding-first MIX launcher and the separate paired design are unnecessary here.

```bash
bash rcc_layout/studies.sh full
```

If one study has already submitted, run only the other. The commands in `delta_mix_snp/README.md` and `enrich_mix18/README.md` work separately. Before resuming an incomplete run, check that its previous workers have stopped.

| Study | Output to inspect |
|---|---|
| Matched simulation | `output/slider_small_delta/paired_snp_full/summary/mix_purity_contrasts.csv`, `archived_uniform_checks.csv`, `mix_dosage_by_k_pve.csv` and the paired figures. Compare original and additive-control cells separately. |
| Enrichment | `enrichment/comparison/mix18/<key>/review.zip`. Inspect support and omissions before comparing the four models. The full MIX tables stay under `summary/susie_mix/iteration_018_snp/<key>/`. |

The simulation uses common dosage LD for all methods, with a historical coding-column comparison. The GTEx analysis reuses native Slider sets and archived annotations. It checks common regions, donor and SNP counts and additive summaries. Donor IDs cannot be independently reconfirmed from the baseline summaries. The GTEx comparison describes retained signals and annotations. Power and coverage require simulated truth.

## Optional private preservation

```bash
python3 rcc_layout/manage.py snapshot
```

This creates a new hash-verified metadata ZIP under `archive/em/`. It uses the reviewed script and marker list plus selected receipts, commits and state files. It omits installed libraries, raw fits, individual genotype and phenotype matrices, and high-volume per-gene audits. Consult `manifest.csv` and `indexed_only.csv`. It cannot replace archived source runs, package environments or a separate storage backup. Preserve Slurm accounting and external cache paths.

The separate historical job is optional. Run it while the old rounds are idle, preferably outside the main analysis arrays. A pilot snapshots round 024. Check its receipt before proceeding through rounds 000–024.

```bash
bash job/maintenance/archive_online.sh pilot
# After the pilot completes
cat archive/em/online_history/iteration_024/verified.json
bash job/maintenance/archive_online.sh full
```

It reads and verifies approximately two million small files, so plan for substantial filesystem traffic. Round 006 includes temporary PLINK files. Keep these private archives on RCC and outside laptop sync. All originals stay in place. Quota and file counts will not fall until a separate decision about retiring originals. See `job/maintenance/README_online.md` for detailed checks.
