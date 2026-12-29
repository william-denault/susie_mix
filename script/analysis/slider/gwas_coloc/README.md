# GWAS fine-mapping and colocalization on Midway3

SuSiE Slider NPMLE versus additive SuSiE 1.0 is the primary comparison. Every matched pair uses the same GWAS component and GWAS evidence. These jobs read existing GTEx expression fits and retain all convergence states of those fits. GWAS fits have separate quality filters. This bundle is independent of the expanded enrichment run.

## Main run

The archive contains `script/analysis/slider/gwas_coloc/core47.tsv` with the 47 studies, source links, builds and available checksums. The sample-size fallback is used only when required by the registered parser. See the individual entries in `engine/gwas_support/` for the study-specific notes.

Copy the archive to your home directory. From the existing project use

```bash
cd /project2/mstephens/wdenault/susie_mix
unzip -n "$HOME/slider_gwas_coloc_rcc.zip"
bash job/enrichment/slider_gwas_coloc.sh check core47
bash job/enrichment/slider_gwas_coloc.sh submit core47
bash job/enrichment/slider_gwas_coloc.sh status core47
```

The default core panel includes **all 47** eligible studies in the frozen registry, including the three starter traits. The previous fits and pilot results remain in place. The launcher verifies the archive, loads Python 3.11.9 when needed, and on workers loads R 4.2.0 and gsl and uses the existing `data/slider_enrichment_coloc/environment/gwas_R42/library.path`. The project needs data.table, susieR with susie_rss and estimate_s_rss, PLINK 2 from the scan or PATH, `results/` and the completed `slider_fit_npmle_unimod/current/` scan with per-gene receipts. Overrides include `GWAS_PYTHON`, `GWAS_R_LIBRARY`, `GWAS_PLINK2` and `SLURM_ACCOUNT`. The default is caslake on pi-dfreedman. The check command checks the code, selection and scan directories. The compute-node prepare step checks the frozen design, R packages and PLINK.

Use `plan` to print the selection without a scan or submission. For a small test before the full panel, reuse the three starter inputs and fit only chromosome 22. This is a plumbing check and may have no usable signals.

```bash
SCALE_RUN=starter_chr22_01 GWAS_TRAITS=ad,crohn,platelet_count GWAS_CHROMS=22 bash job/enrichment/slider_gwas_coloc.sh submit core47
SCALE_RUN=starter_chr22_01 bash job/enrichment/slider_gwas_coloc.sh status core47
```

## Other panels

Each panel has its own plan, status, outputs and default run ID. These are **additional** runs. The default Pan-UK Biobank pilot selects six EUR phenotypes. The default FinnGen pilot requests four R13 endpoints and requires your authorized local manifest. Read the [panel guide](../gwas_panels/README.md) for IDs, storage, data terms and sample sizes.

```bash
bash job/enrichment/slider_gwas_coloc.sh submit panukb
export FINNGEN_MANIFEST="$HOME/finngen_R13_manifest.tsv"
bash job/enrichment/slider_gwas_coloc.sh submit finngen
```

Use `list` for available IDs. For example, to preview the full selected Pan-UKB panel use

```bash
SCALE_RUN=panukb207_v1 GWAS_TRAITS=all bash job/enrichment/slider_gwas_coloc.sh plan panukb
```

Replace `plan` with `submit` only after budgeting for 468.62 GB of compressed inputs plus working space. For FinnGen, use the manifest obtained via [FinnGen access](https://www.finngen.fi/en/access_results), keep it private and export the same path again for resume or report. Choose an explicit subset with comma-separated `GWAS_TRAITS`. For subsequent status or resume commands supply the same panel and `SCALE_RUN`. Do not start overlapping downloads of the same raw sources or LD files in separate runs. Wait for the initial reference preparation before starting additional panels.

## What runs

- Original releases stay under `data/slider_enrichment_coloc/raw` with checksums and provenance. Audited GRCh38 tables and signed LD inputs stay under `derived`. Existing compatible inputs are reused. For original public files already staged elsewhere use `CORE47_DIR/<trait>/<original filename>`. The AD and platelet downloads use the pinned recovery releases. The `download` command downloads the entire selection and LD inputs in the foreground. Normally let Slurm handle this via submit.
- A wave contains up to four traits by default. Prepare freezes the targets, then LD and summary-statistic tasks run. GWAS fine-mapping runs per chromosome and trait. Default screen P ≤ 5e-8, cis interval plus 100 kb on each side, at least 100 usable SNPs, LD coverage ≥ 0.8, at most 10,000 SNPs and maximum LD inconsistency parameter 0.1. Check each trait's `gwas_counts.csv` and `gwas_audit.csv` for exclusions. The default 525-sample 1000 Genomes EUR LD screen is exploratory. For inference use a suitable matched GRCh38 PLINK reference, especially Finnish LD for FinnGen. See the panel guide.
- Coloc runs on the accepted traits of each wave using the existing matched-component pipeline. The primary scope is native CS purity > 0.5. The all-reported scope and optional unimodal prior (`FU_METHODS=both` on a fresh run) are sensitivities. The model requires at least 100 common SNPs and 90% retained mass. Priors p1 and p2 are 1e-4 and p12 is 1e-5. Joint support requires H4 ≥ 0.8 under each model. Inspect both changes in H4 and changes in the top shared SNP conditional on H4. An eQTL lead change need not change that SNP.
- The advance job submits the next wave automatically. This needs compute-node sbatch as on the starter project. Submission limits default to two simultaneous statistics workers, three LD workers, six fit workers and eight of 48 extraction workers. Each job has a 23-hour ceiling. Adjust `SCALE_BATCH`, `GWAS_PARALLEL`, `GWAS_SHARDS`, `FU_WORKERS` and `FU_PARALLEL` on a fresh run. Large traits can benefit from several shards per chromosome. More shards increase repeated reads. The wrapper keeps each fit array at 500 tasks or fewer.

## Progress and recovery

The status command prints separate counts of traits that finished, traits with no usable GWAS component and traits with no assessable coloc comparison. The last category checks NPMLE against SuSiE 1.0 across all reported sets, including unmatched components. An assessable component alone does not imply a matched CS pair. Use the high-purity matched table for the manuscript denominator. For large external LD references, note the 100 million genotype-entry limit per window. An oversized window is recorded as excluded. Use an appropriate representative subset of donors.

The working directory is `data/slider_enrichment_coloc/runs/expanded_coloc/<panel>/<run>`. The default run is the panel name followed by `_v1`. Keep the plan, append-only job list, logs, wave records, trait audits, comparison blocks and verification receipts. A failed trait does not remove successful ones. An LD or setup failure stops the queue. A failed comparison leaves that wave's affected traits pending. Check status once at a time. Once the queue drains and you have addressed any failures, use

```bash
bash job/enrichment/slider_gwas_coloc.sh resume core47
```

Resume uses the frozen selection and settings. It retries unfinished traits, reusing compatible fits and comparison blocks. Use a new `SCALE_RUN` for changed methods, sources, LD, settings or code. `report` queues a fresh report using available completed traits. A partial report is explicitly labelled and exits with a failure status. A trait with no usable GWAS components after a complete audit is counted as processed and flagged separately in `status.tsv`. It contributes no tests for sharing.

Transfer the ZIP printed by `status` under `enrichment/comparison/expanded_coloc/<panel>/<run>/<wave>/`. Inspect `status.tsv` first, then `tables/coloc_report.pdf`, `tables/primary_switches.csv`, `tables/matched.csv` and `tables/components.csv` when present. See [reading the report](../coloc_report/README.md) for denominators, shared, non-overlapping and new classes, and the difference between supported switches and weak changes in rank. Counts across tissues and correlated traits do not represent independent loci.

Offline tests from the extracted project root include `python3 -B script/analysis/slider/gwas_coloc/test_workflow.py`, the panel tests and the R tests described in the linked guides.
