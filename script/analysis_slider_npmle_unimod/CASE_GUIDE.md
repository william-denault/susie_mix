# Slider case plots and multi-tissue examples

For an existing December 13 installation, upload `slider_cases_fix_rcc_2026-12-14.zip` to your home directory. This update replaces the case selector, this guide and the checksum list. It retains all credible sets in a selected gene and tissue when checking the count panel. Each lfsr screen still highlights only qualifying leads.

```bash
cd /project2/mstephens/wdenault/susie_mix &&
unzip -o "$HOME/slider_cases_fix_rcc_2026-12-14.zip" -d . &&
sha256sum -c script/analysis_slider_npmle_unimod/CASE_SHA256SUMS.txt &&
bash script/analysis_slider_npmle_unimod/run_cases.sh submit
```

For a new installation use the full `slider_cases_rcc_2026-12-14.zip` instead. Use only one of the two submission commands.

```bash
cd /project2/mstephens/wdenault/susie_mix &&
unzip -n "$HOME/slider_cases_rcc_2026-12-14.zip" -d . &&
sha256sum -c script/analysis_slider_npmle_unimod/CASE_SHA256SUMS.txt &&
bash script/analysis_slider_npmle_unimod/run_cases.sh submit
```

Use the following command to check the queue, the most recent logs and the last published totals.

```bash
bash script/analysis_slider_npmle_unimod/run_cases.sh status
```

The archive contains only additions under `script/analysis_slider_npmle_unimod/`.
The manifest also checks the four saved runtime helpers that the case scripts use.
If any checksum fails, inspect the reported file before submission. The launcher
does the same check on each worker. The local source and RCC are separate copies.
`plot_slider_selection.R` is the earlier nine-PDF selection script, included here
for reference. This workflow never runs it. The deployed scan and the original
selection launcher keep their original paths.

## Where to look

For each of `npmle` and `unimodal`, open
`slider_fit_npmle_unimod/summaries/<method>/vs_susie1.0/plot/`.

* `slider_more_cs/0_vs_1/`, `slider_more_cs/1_vs_3/`, etc. follow the count
  panel. The first number is SuSiE 1.0 and the second is Slider. Every occupied
  cell with more Slider sets has a folder. Count only CSs with minimum absolute
  correlation strictly above 0.5. Include comparable zero-CS fits and regions
  with no TSS. There is no maximum count in the code.
* `slider_cs_lfsr_lt_0.05/` covers every reported Slider CS with CS-level
  delta lfsr below 0.05. This uses the saved posterior across CS members.
* `slider_lead_lfsr_lt_0.05/` uses the lead SNP's conditional delta lfsr instead.
  Both lfsr screens cover all CS purities. Each includes a `selected_cs.csv`.
* `slider_page_index.csv` maps each selection, gene and tissue to a PDF and
  page. Each region has one page per matching selection, with all reported
  Slider leads. Volumes contain at most 100 pages. The asterisk marks a
  qualifying lead SNP. A single SNP can lead several sets.
* `slider_case_credible_sets.csv`, `slider_case_index.csv`,
  `slider_selection_audit.csv` and `slider_more_cs/count_matrix.csv` give
  the underlying selections, missing records and denominator checks.

The top panels use saved **marginal PIPs**. The earlier case plots used
CS-pruned PIPs, which can mask the signal in zero-CS fits. Each lower panel
shows normalized and sex-adjusted expression against 0, 1 or 2 copies of
the lead's globally minor allele. For each other distinct reported Slider
lead, subtract the additive and heterozygote contributions from the saved
full model, using the joint posterior moment E(beta times delta). This
describes the fitted signal conditional on those other lead contributions.
It does not re-estimate effects or adjust for every SNP in the region.

## Prioritizing examples

Start with `slider_fit_npmle_unimod/summaries/slider_case_studies/both_priors_ranked.csv`.
Each row matches a gene and exact SNP ID in at least two of the **same**
tissues under both priors. `page_npmle` and `page_unimodal` point to each
method's `multi_tissue_slider/tissue_profiles.pdf` under the plot folder.
`both_priors_tissues.csv` also includes individual shared tissues for
candidates that qualified in two tissues separately under each prior.

The screen checks all members of high-purity Slider CSs, including non-leads,
without requiring an available SuSiE 1.0 result. Within each gene, tissue
and SNP, use the highest-alpha containing high-purity component, breaking
ties by the lowest component index. Use unforced SNP-specific delta lfsr
below 0.05 in at least two tissues. The posterior mean and 95% equal-tailed
interval condition on inclusion in the selected component. The lfsr
includes the probability at zero plus the smaller sign probability.

Each method's `multi_tissue_slider/ranked_candidates.csv` lists all hits.
`strong_example` requires a converged fit with the SNP leading its selected
CS and marginal PIP at least 0.5 in at least two qualifying tissues.
`candidate_tissues.csv` also links to expression pages for qualifying leads.
`high_purity_members.csv` gives the repeated memberships checked.
Prioritize shared high-PIP leads and inspect genotype counts and replication
of direction. Mixed directions are allowed. Low lfsr alone says little about
SNP inclusion. Both priors use the same samples, and linked SNPs can give
similar signals. Treat these examples as descriptive motivation for a joint
model. They establish neither causality nor independent replication.

## Execution and restart

The Slurm launcher requests pi-dfreedman on caslake, R/4.2.0 and gsl, one CPU,
24 GB and 23 hours per job. It prepares a plan, runs 16 extraction workers
with up to six at once, renders the two priors in parallel, then verifies
the outputs. It requires the original indexed Slider fits, SuSiE 1.0 results,
expression cache, GTEx genotype files, PLINK2 and frozen runtime. It reads
saved fits and reconstructs genotypes only for selected cases. PLINK writes
temporary files to job scratch. No SuSiE fit is submitted or modified.

Logs, the cache and `run_summary.csv` are under `summaries/slider_case_studies/`.
Check the latest verification log for successful completion. Inspect
`slider_page_index.csv` for missing baselines, expression-only failures
and nonconvergence. Check `multi_tissue_slider/extraction_errors.csv` and
the upstream error counts separately. Failed extraction blocks and partial
pages are flagged. After addressing the cause, once these jobs have left
the queue, repeat the submit command. The workflow reuses successful blocks
of 40 genes when the inputs match and republishes its own PDFs and indexes.
Existing fits, analysis checkpoints and earlier plot folders are preserved.
