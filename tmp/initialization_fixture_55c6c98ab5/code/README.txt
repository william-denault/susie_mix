Independent Midway3 lead-eQTL initialization scan
================================================

Upload slider_initialization_attempt_midway3_rcc_2026-11-17.zip to Midway3:
  cd /home/wdenault &&
  unzip slider_initialization_attempt_midway3_rcc_2026-11-17.zip &&
  cd slider_initialization_attempt_midway3_2026-11-17 &&
  bash start.sh

New output directory (underscores make terminal paths easier):
  /project2/mstephens/wdenault/susie_mix/initialization_attempt

This does not modify the informed-prior EM, the uniform-prior EM, any existing
package library, or the Midway3 smoke test. It snapshots only the immutable
informed-EM model to reuse the same approximately 18,263-gene list and renamed
gene map. It scans all available broad SMTS tissues under the original data QC;
it does not restrict tissues to previously successful SuSiE fits or credible sets.

The final main table has EXACTLY six columns, in this order:
  gene, tissue, lead_type, p_additive, lBF_slider, posterior_mean_slider
lead_type is add or slider. add selects the smallest two-sided marginal additive
p-value; slider selects the largest univariate slider log Bayes factor. Both
rows retain their own SNP's additive p-value, slider lBF and posterior mean.
The same SNP may legitimately appear under both selection methods. Ties are
broken by SNP identifier. Selection uses log p-values to avoid underflow ties.
No association p-value or BF filtering is applied. Non-lead association results
are discarded. A separate detailed lead table retains SNP IDs, genotype counts,
posterior SD/interval, the 17 posterior weights and other QC metadata.

Execution
---------
One setup job reads the expression matrix once and creates compact per-gene
inputs with library totals computed across ALL expression rows. This avoids
loading the full expression matrix in every gene job. Setup: 48G, two CPUs.
R/4.2.0 and its data.table are sufficient. No susieR/susieRSlidePrior installation
or GSL is required for the production scan. The numerical formula is checked
locally against the actual compiled slider-prior kernel.

One Slurm array task per gene, processing all tissues, with no inter-gene EM
barrier. A resident controller polls every 60 seconds and refills available
slots. Maximum 998 own worker tasks; the conservative total budget of 1000
counts all your queued/running Midway3 jobs, including held and unrelated jobs.
The controller and its successor also consume slots. Slurm availability and
limits determine how many actually RUN concurrently; 998 is not guaranteed.
Account pi-dfreedman, partition caslake. Gene jobs use one CPU, 8G initially,
24G on a second attempt and 48G on a third attempt (six-hour limits). Cached
expression inputs make these jobs much smaller than the full SuSiE workers.
PLINK is limited to one thread and a 4000 MiB workspace. No other jobs are
cancelled, suspended or released by this workflow. No scancel/scontrol is used.

Gene/tissue checkpoints retain only the leads and audits; completed tissues
are reused after worker interruption. Submission intents prevent replay after
an ambiguous sbatch acknowledgement. resume.sh reconciles job identity using
the queue, accounting and job-start acknowledgements before new submissions.
Repeated start.sh does not duplicate a setup. A failed setup/controller can be
resumed after inspecting its error; existing gene results remain intact.

After all genes complete (or exhaust three attempts), an aggregation job is
launched automatically. Finished tissues from a failed gene are retained from
its checkpoint; unfinished tissues remain explicit NA rows with audit reasons.
SUMMARY_DONE reports COMPLETE_WITH_FAILURES when applicable, never
silently treating failed gene jobs as successful estimates.

Monitor / resume on Midway3
--------------------------
  bash status.sh
  bash resume.sh
Logs: initialization_attempt/logs/ (setup_*.out/.err, gene arrays, controller,
aggregate). ERROR.json records orchestration errors. failures.json records
gene jobs that exhausted their attempts. No automatic clearing of an error
by the controller; resume.sh is an explicit restart request.

Outputs (created automatically)
-------------------------------
  summary/lead_snps_all.csv.gz       exact six-column table, all rows
  summary/lead_snps_all.rds          same table for RStudio
  summary/lead_snps_details.csv.gz   selected SNP IDs + posterior/QC details
  summary/lead_snps_details.rds      same detailed table
  summary/tissue_audit.csv           eligibility, sample and SNP counts
  summary/gene_outcomes.csv          completed/failed genes
  summary/status_counts.csv         summary of tested/skipped/failed rows
  summary/index.html                readable table preview and download links
  summary/plots_unfiltered/         unfiltered distribution PDF and pooled weights

In RStudio:
  root <- "/project2/mstephens/wdenault/susie_mix/initialization_attempt"
  leads <- readRDS(file.path(root,"summary/lead_snps_all.rds"))
  View(leads)
  selected <- subset(leads, p_additive < 1e-6)  # optional AFTER the scan
  source(file.path(root,"code/plot_leads.R"))
  plot_initialization(root, p_cutoff=1e-6)
This writes separate filtered plots/pooled posterior weights; original tables
are preserved. The plot script uses ALL tested rows by default.

Statistical definition / original QC
-----------------------------------
Same cis window +/-500 kb around TSS, PLINK SNP-only biallelic variants with
duplicate IDs excluded, complete hard calls across the genotype cohort,
global MAF >0.05, global HWE chi-square p >=1e-8, minor-allele orientation.
Within tissue: original first matched sample per subject, finite expression
and positive library size, observed sex, N>=50, total minor-allele count>=5,
nonconstant genotype. Broad SMTS tissue grouping and sample ordering match the
original scan. Library-size normalization, log1p, rank normal transform,
residualization on sex, then a second rank normal transform also match it.
No extra read-count, credible-set, N>=300 or association significance screen.
Unavailable/QC-skipped pairs retain two NA lead rows and their audit reason.

Additive p-values use an intercept and slope, Student t with N-2 degrees of
freedom, matching the original scan's correlation/linear-regression screen.

Slider model for each SNP separately:
  y = intercept + beta * [x + delta * I(x=1)] + error
  delta ~ uniform on seq(-1,1,length.out=17)
  beta ~ N(0,V), V=0.2*var(y), on the unstandardized hard-call scale
  sigma2=var(y), fixed at the tissue null-model estimate for every SNP
Beta is integrated analytically; delta is summed over all 17 points. The
reported lBF is NATURAL LOG of this model's Bayes factor versus beta=0.
This is a fixed-variance univariate Bayes calculation, not per-SNP iterative
variance estimation and not a multi-SNP SuSiE/IBSS fit. The effect prior uses
SuSiE's default starting variance scale, held fixed to make comparisons fast
and consistent. sigma2 and V are retained in the detailed table.

Delta -1 is recessive, 0 additive, +1 dominant relative to the globally minor
allele. The uniform prior is used for EVERY retained SNP. Unlike the full EM
fitter's min_obs safeguard, a genotype class count <5 is flagged in the lead
metadata, not forced to an artificial delta=0 posterior. These SNPs remain
available for your later filtering. Full 17-point posteriors are saved for
both selected leads; posterior means alone can hide broad uncertainty.

Lead selection and marginal LD can bias the observed distribution, so these
tables/pooled weights are candidate initialization summaries, not a direct
unbiased estimate of the causal-SNP prior. No EM prior is changed automatically.

RCC caslake limits: https://docs.rcc.uchicago.edu/slurm/partitions/
