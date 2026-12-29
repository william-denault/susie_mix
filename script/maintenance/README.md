# Maintenance and release checks

Run from the project root with Python 3.6 or newer. These tools require only the standard library.

For the existing RCC review, start with [RCC_UPDATE.md](RCC_UPDATE.md). The combined release reads the existing review and performs targeted checks. Avoid a repeat traversal of 3.56 million files. A fully updated report can be created separately when another inventory is warranted.

| Tool | Purpose |
|---|---|
| `compare_review.py` | Match the synced RCC catalogue to the laptop using fingerprints and the reviewed relocation map. Choose a fresh destination with `--out`. |
| `manage_rcc.py` | Released as `rcc_layout/manage.py`. Plan or add project-local navigation links and create a private metadata snapshot. |
| `build_update.py` | Package the reviewed layout and optional archive job. Add `--combined` to bundle both validated analysis releases. |
| `inventory.py` | Standalone portable inventory. Reads file metadata and scripts. Never loads fitted R objects, runs analysis code or follows directory links. |
| `rcc.py` | Combines the inventory, baseline file list and relocation preview into a compact review ZIP. |
| `archive_em.py` | Copies selected code, metadata and receipts into a new private ZIP with a hash manifest. Large matches appear in a separate table. Read [EM_HISTORY.md](EM_HISTORY.md) before retiring any EM source. |
| `organize.py` | Builds a preview or creates the folder hierarchy and aliases. File moves require the explicit option described in the [root guide](../../README.md). |
| `layout.py` | Authoritative model and topic map. Review this list when new runs become available. |
| `legacy.py`, `moves.csv` | Conservative source-reference checks and a finite, hash-verified list of relocations. Unrecognized RCC scripts are never moved. |
| `build_rcc.py` | Builds the project tools release from an explicit list of code and guides. It excludes all results and private inventories. |

A completed round in an iteration ledger is a candidate for the final scan. Confirm its fit and receipt counts on the cluster. Record the RCC run ID and use a stable iteration-specific path in the paper. Keep the original baseline files at their existing locations. A generated view is a navigation aid and shares its underlying data.

```bash
python3 -m unittest discover -s script/maintenance/tests
Rscript --vanilla script/generate_summary/susie_mix/tests/test_mix_snp.R
Rscript --vanilla script/generate_summary/susie_mix/tests/test_iteration18.R
# When the verified tracks are available
Rscript --vanilla script/generate_summary/susie_mix/tests/test_verified_bed.R
python3 script/maintenance/build_rcc.py
```

Use `unzip -n` on the first upload to preserve existing files. Review any mismatches with `sha256sum -c script/maintenance/RCC_SHA256SUMS` before using the release. The release includes the five project helpers used by the MIX scanner as a fallback. Existing files stay in place. The historical simulation plots require the separate existing simulation sources and saved summaries.

Do not upload the local EM snapshot or raw outputs with the code. A metadata snapshot supplements the retained fits and does not include donor matrices. Archive private Slurm accounting by job ID before those records expire.
