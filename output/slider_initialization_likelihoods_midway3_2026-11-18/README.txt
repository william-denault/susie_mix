Lead-eQTL likelihood matrices, Midway3 extension (2026-11-18)

Run on Midway3:
  cd /home/wdenault
  unzip slider_initialization_likelihoods_midway3_rcc_2026-11-18.zip
  cd slider_initialization_likelihoods_midway3_2026-11-18
  bash start.sh
  bash status.sh

Source scan:
  /project2/mstephens/wdenault/susie_mix/initialization_attempt
New extension and output:
  initialization_attempt/likelihoods_2026-11-18/results

This extension reads existing results. It does not edit the scan code, cancel
or requeue jobs, refit genes, change QC, or replace the current prior. It checks
the original code and configuration against the delivered 2026-11-17 bundle.
The six-column summary and original plots continue to be generated as before.
The six-column RDS/CSV are copied byte-for-byte into the new results folder.

One 16G, one-CPU exporter job runs under pi-dfreedman on caslake. If the scan is
still running, it checks SUMMARY_DONE.json every 60 seconds and exports once
the original aggregation finishes. It rotates at five hours if still waiting
(six-hour job limit). It may briefly have a dependent successor. Original scan
workers count these exporter jobs in their all-user 1000-slot budget. If all
slots are occupied at launch, start.sh asks you to rerun when a slot opens.
No claim is made that these queued jobs will run immediately.

Repeated start.sh does not duplicate an active export. Uncertain sbatch replies
are reconciled by unique name/receipt/accounting, never blindly replayed. Use
resume.sh after inspecting ERROR.json and logs if an exporter fails or the
source scan needed repair. Failed staging directories are retained for review.
Results are published as one directory only after validation and checksums.

Outputs in results/:
  lead_snps_all.rds / .csv.gz   unchanged six-column summaries
  tissue_index.csv             exact tissue -> filenames, row counts
  delta_grid.csv               17 ordered values, -1,-0.875,...,0,...,+1
  unavailable_records.csv.gz   rows with unavailable estimates/QC failures
  tissues/tissue_001/add.rds   lead with smallest additive p-value
  tissues/tissue_001/slider.rds lead with largest uniform-prior slider BF
  tissues/tissue_001/add_log_likelihood.csv.gz     metadata + 17 log L values
  tissues/tissue_001/slider_log_likelihood.csv.gz  metadata + 17 log L values
  likelihood_helpers.R        loading and p-value filtering helpers
  provenance.json, SHA256SUMS  source/output identity and validation records

Each RDS contains:
  log_L         rows=eQTL records, columns=17 slider values; full log likelihood
  L             numerically stable row-scaled likelihood, max per row = 1
  log_scale     log_L[i,j] = log(L[i,j]) + log_scale[i]
  log_BF        component log Bayes factors versus the shared null
  log_null      row-specific null log density
  row_metadata  aligned gene/SNP/tissue/lead identity, additive p-value,
                posterior slider mean, uniform BF, sample size, QC, etc.
  delta_grid, tissue, lead_type, model

No association p-value or BF threshold is imposed at export. Only rows with
status != 'ok' lack a likelihood and are omitted from matrices; those rows stay
in the original summary and unavailable_records.csv.gz. Two selections may
choose the same SNP; it remains represented separately in the two matrices.

RStudio example (after export completes):
  results <- '/project2/mstephens/wdenault/susie_mix/initialization_attempt/likelihoods_2026-11-18/results'
  source(file.path(results, 'likelihood_helpers.R'))
  tissue_names <- unique(read.csv(file.path(results, 'tissue_index.csv'))$tissue)
  tissue <- tissue_names[1]  # replace with the tissue name you want
  add <- read_slider_likelihoods(results, tissue, 'add', p_cutoff=1e-6)
  slider <- read_slider_likelihoods(results, tissue, 'slider', p_cutoff=1e-6)
  add$log_L
  add$row_metadata
  all_add <- read_slider_likelihoods(results, tissue, 'add', p_cutoff=NULL)
  tighter <- filter_slider_likelihoods(all_add, p_cutoff=1e-8)
  saveRDS(tighter, file.path(tempdir(), 'filtered_additive_leads.rds'))

Filtering is read-only and uses strict p < cutoff, from the saved log p-value
when available to avoid underflow. The slider-selected SNP is filtered on its
OWN additive p-value. Empty selections remain valid 0 x 17 matrices; choose a
less strict threshold before fitting a mixture to such a matrix.

Optional mixsqp usage (package installation and prior fitting are not automatic):
  stopifnot(nrow(add$log_L) > 0)
  fit <- mixsqp::mixsqp(add$log_L, log=TRUE,
                       control=list(tol.svd=0, eps=0))
  fit$status
  fit$x
Check convergence and the simplex constraint before using fitted proportions.
https://stephenslab.github.io/mixsqp/reference/mixsqp.html

Likelihood definition and exact recovery:
The unchanged scan uses centered phenotype y, z_delta = centered genotype +
delta * centered heterozygote indicator, beta ~ N(0,V), and Gaussian residuals.
It fixes sigma2=var(y) and V=0.2*var(y). Its 17-point slider prior is uniform.
Writing w_ij for saved posterior probabilities and B_i for the saved integrated
BF (lBF_slider = log B_i):
  log BF_ij = log(w_ij) + log(17) + log B_i
  log p0(y_i) = -0.5 * [n_i*log(2*pi*sigma2_i) + (n_i-1)]
  log L_ij = log BF_ij + log p0(y_i)
The null expression follows from sum(centered y^2)=(n-1)*var(y). Beta is
integrated out; variances and centering are conditioned on their frozen values.
This is the same centered-data likelihood convention as the comparison script,
but preserves this scan's fixed variances rather than its fitted variances.

Using log_L or the row-scaled L gives the same mixture-weight optimum.
Weights and saved Bayes factors are read from RDS, not rounded CSV values.
The exporter checks normalization, finite positive probabilities, the delta=0
BF and posterior mean, and V/sigma2. It stops if a weight is zero: it will not
invent a finite likelihood for a tail lost to numerical underflow.

Lead selection is kept exactly as in the original scan. These matrices are
useful for an empirical-Bayes starting prior; lead selection and optional
association filtering can affect the resulting distribution. This extension
does not claim an unbiased genome-wide causal-slider prior.
