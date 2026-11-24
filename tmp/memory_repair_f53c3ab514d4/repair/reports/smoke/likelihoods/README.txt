Likelihood matrices for the unchanged 2026-11-17 scan.
The original six-column summary is copied byte-for-byte. No association filtering was applied.
tissue_index.csv maps exact tissue names and lead types to RDS and CSV files.
log_L: full Gaussian beta-integrated log likelihood at each slider, using frozen variance estimates.
L: row-scaled likelihood; log_L = log(L) + log_scale. Use log_L with mixsqp(log=TRUE).
RDS row_metadata is aligned to matrix rows; delta_grid gives columns from -1 to +1.
Only unavailable/failed-QC rows are omitted from matrices; they remain in the six-column summary and unavailable_records.csv.gz.
Filtering helper: read_slider_likelihoods(results, tissue, lead_type='add', p_cutoff=1e-6).
lead_type='slider' uses that lead SNP's own additive p-value. NULL keeps all available rows.
Likelihoods reuse sigma2=var(y), V=0.2*var(y), uniform 17-point prior; no nuisance parameters are re-estimated.
These selected-eQTL likelihoods do not adjust for lead selection and should not be interpreted as an unbiased genome-wide causal-slider distribution.
