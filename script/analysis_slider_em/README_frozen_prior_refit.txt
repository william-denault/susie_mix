READ-ONLY PRIOR REFIT FROM SAVED SLIDER FITS

RStudio: keep 10_refit_saved_slider_prior.R, frozen_prior_refit_functions.R,
and slider_em_utils.R together. Edit SETTINGS in the first file, then Source.
Dependencies: mixsqp and ggplot2. No SuSiE fitting package or genotype data needed.
Default source: results_slide_prior_smooth_em_2026-11-19/iteration_001/results.
Default output: a NEW timestamped folder under summary_slider_em. An existing
output folder is rejected. Source fits and their priors are never overwritten.

The latest RCC gene checkpoints are not available on the local machine used to
prepare this script. Their saving code was inspected: it saves fit_slide_prior,
including delta_prior, delta_prior_counts, alpha, V, delta_forced and input_p.
The extractor was tested using native susieRSlidePrior fits and indexed fixtures.
Run it on RCC to verify/extract the actual files. Aggregated tissue counts or
prior-history CSV files alone are NOT enough.

WHAT IS FITTED

The fit is a discrete probability vector on delta = -1,-.875,...,1.
The zero-mode option enforces pi_1 <= ... <= pi_9 >= ... >= pi_17.
It is asymmetric. There is no subsequent ash() call and no smoothing.
Represent pi = B a, a>=0, sum(a)=1, where the 81 columns of B are all discrete
uniforms on contiguous intervals [a,b] of grid INDICES with a<=9<=b.
B[j,(a,b)] = 1{a<=j<=b}/(b-a+1). The interval [9,9] is the zero atom.
Mixture coefficients need not be decreasing; the resulting pi has the constraint.
This is a discrete analogue of the uniform-mixture idea behind unimodal ASH,
not its continuous density plus independent zero-atom model.

MATH: FINAL PARTIAL-RESIDUAL VERSION USED IN THE SIMULATION

For gene i, effect ell, tissue t, let
  r_ilt = y_it - sum_{h != ell} E[f_ iht | saved fit].
Hold this vector, sigma_it^2 and V_ilt fixed. For a candidate SNP s and slider
grid value delta_j, z_itsj is its centered slider predictor (G + delta_j H).
Define d_itsj = z_itsj' z_itsj and u_iltsj = z_itsj' r_ilt. The Gaussian BF is
  BF_iltsj = (1 + V_ilt*d_itsj/sigma_it^2)^(-1/2)
             * exp{ V_ilt*u_iltsj^2 /
                     [2*sigma_it^2*(sigma_it^2+V_ilt*d_itsj)] }.
Average over SNPs using their fixed SNP-prior weights w_its:
  M_iltj = sum_s w_its BF_iltsj.
Without forced/null SNPs, the frozen score is
  F_t(pi) = sum_{i,ell} log[sum_j pi_j M_iltj].
Maximize F_t over either the unrestricted simplex or pi=B a. mixsqp optimizes
the mixture coefficients with component likelihood matrix M B. SNPs forced
additive or an explicit null SNP supply a separate prior-independent term c_ilt:
  F_t(pi) = sum_{i,ell} log[c_ilt + sum_j pi_j M_iltj].
It can be absorbed by replacing every M_iltj by M_iltj+c_ilt because sum(pi)=1.
V==0 components provide a constant likelihood and are excluded.

This score multiplies conditional-effect factors built using fitted residuals.
It is NOT the full marginal likelihood obtained by integrating all effects
together. The residuals depend on one another and on the original fitted prior.
Increasing this score does not guarantee increasing the full marginal likelihood
or the original variational ELBO. It is a plug-in conditional/composite score.

MATH: WHAT CAN BE EXTRACTED FROM SAVED POSTERIORS WITHOUT RAW DATA

The saved posterior for each component corresponds to that component's last
coordinate update. Later coordinate updates can change its final partial
residual. Therefore this route is exact for the SAVED coordinate likelihood,
not necessarily the recomputed final-residual likelihood above. At a stationary
fit they agree; iteration-cap fits can differ. Even a converged tol=.001 native
test showed differences in earlier components, while the last component matched
to numerical precision. The script labels this distinction explicitly.

For each saved fit use its OWN actual prior p_old[j]. Do not use a tissue-average
prior, the initial smooth curve, or the last online prior for all genes.
Let q_j = delta_prior_counts[ell,j]: posterior mass for slider j summed over
free-slider SNPs only. Let q_fixed be the posterior SNP mass on forced-additive
and explicit-null SNPs, recovered from alpha and metadata. Bayes' rule gives
  q_j = p_old[j] M_j / Z_old;   q_fixed = c / Z_old.
Thus a row of relative likelihoods is
  A_j = q_fixed + q_j/p_old[j].
For ANY candidate pi on the simplex,
  sum_j pi_j A_j = [c + sum_j pi_j M_j]/Z_old.
The unknown row scale Z_old drops out of optimization. At p_old the row score
equals one. The code verifies this, verifies free-SNP posterior sums, excludes
V==0, and rejects missing fields or any p_old[j]==0. Zero prior support cannot
be reconstructed by division. A positive prior does not rescue posterior values
lost to floating-point underflow; stored zero entries are audited.

The resulting fit uses sum_rows log(A pi), with the same constraints as above.
This also permits fits created with different positive priors or minibatches.
It does not remove dependence of their residuals/variances on those original priors.
No credible-set or association-P-value selection is applied by default.
Iteration-cap fits are included and flagged by default; use converged_only=TRUE
for a converged-only sensitivity run, recognizing that this changes the cohort.

COMPARISON WITH MINIBATCH EM

For frozen M, the conditional slider posterior under candidate pi is
  q_iltj(pi) = pi_j M_iltj/[c_ilt + sum_k pi_k M_iltk].
An ordinary unrestricted EM step normalizes the sum of these q vectors.
Repeated EM to convergence on the SAME frozen matrix and mixsqp target the
same mixture likelihood, subject to numerical convergence and the same penalties.

In the online multi-effect simulation, each batch is instead fitted under its
current prior: residuals, variances and posteriors are refreshed for that batch.
It then uses S_new=.2 S_old+.8*(sum_batch q)/300 and pi_new=S_new/sum(S_new).
Sixty disjoint batches are one pass, not sixty full-data EM iterations. There is
no repeated all-gene optimization on a common final matrix. Results can depend
on the batch order and starting prior.

The saved-likelihood refit freezes the likelihood rows and optimizes the prior
jointly across all selected genes to numerical convergence. Iterative 17/81-column
mixture optimization is cheap compared with refitting all SNP/effect models.
Large checkpoint files still have an I/O cost. Weak effects can return nearly
the input prior as posterior counts, slowing finite EM updates. Exactly flat
likelihood rows are constant in the frozen objective and do not locate its optimum.

PSEUDOCOUNTS AND OUTPUTS

zero_pseudocount=0 matches the simulation comparison. Setting it to 10 adds
10*log(pi_9) in BOTH methods. This is a preference for zero in NPMLE, not a
unimodality constraint. Method Unimodal0 separately enforces the full shape.
Outputs: refit.rds (likelihood rows, fits, source priors, provenance),
refitted_priors.csv, component_audit.csv, fit_audit.csv, errors.csv, PNG/PDF plots.
Dots denote probabilities below 1e-6; triangles otherwise. Stored values are
unchanged. Per-component ordering in likelihoods follows used=TRUE audit rows
for the corresponding tissue. A failed/incomplete source file stops fitting;
the error CSV identifies it. New files arriving after the snapshot are not included.

The priors describe slider values of effects. A null gene (no genetic effect)
is not the same as a gene with a causal additive effect (delta=0).
