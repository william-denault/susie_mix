18,000-GENE EXPERIMENT WITH EXACTLY 20% NULL GENES

RStudio: keep run_null20.R, run_fast.R, run_simulation.R and fast_slider.cpp
together, open run_null20.R and Source. Dependencies are described in README.md.
The shared CONFIG is in run_simulation.R; null-specific settings are in run_null20.R.
Outputs go to results_18000_null20 beside the scripts. Completed batches are
checkpointed and resumed with identical scientific settings. Worker count may
change without changing the model or checkpoint compatibility.

DESIGN
One tissue; 18,000 genes; 500 individuals; 100 independent candidate SNPs/gene.
Exactly 3,600 genes are selected randomly, without replacement, to have no QTL.
They have zero genetic signal and Gaussian noise with theoretical variance one.
The remaining 14,400 have 1-4 distinct causal SNPs (uniform count), together
explaining 15-25% of expression variance. There is no gene-association filtering.
The fitter never uses true null status, causal SNP identities or true effect count.

Genotypes and errors are paired to the original all-QTL experiment. For null
genes the genetic signal is removed and the original random error is rescaled
to variance one. Signal genes are unchanged. The causal-slider prior is unchanged:
50% at zero, 20% in the negative tail, 30% in the positive tail, positive at all
17 grid locations, with pyramid-like asymmetric tails.

A NULL GENE IS NOT A DELTA=0 QTL. A null gene has no genetic effect and therefore
no causal slider draw. A nonzero genetic effect with delta=0 is additive.
The displayed truth is the distribution of slider values among causal effects.

FITTING
Estimate residual and effect variances per gene in L=1 under a uniform slider
prior. Freeze them for the NPMLE and discrete zero-mode mixture fits. No zero
pseudocounts are used in this simulation. Add a 0.001 floor by the normalized
blend 0.001+(1-17*0.001)*pi at initialization only.
Each online path then fits L=4 models in 60 shared disjoint batches of 300 genes,
re-estimating variances, with constant rho=.8. Zero-mode is enforced for the
corresponding INITIAL estimate; both online paths subsequently update unrestricted
weights. Sixty batches are one pass through genes, not 60 full-data EM iterations.

The inexpensive alternatives are the same as in README.md: pooled posterior
counts, mean of last 20 online priors, one extra L=1 variance-refresh pass, and
unrestricted/zero-mode fits to saved final partial-residual likelihoods.
Frozen likelihood refitting changes only the tissue prior and involves no extra
iterative gene fitting. Its conditional-effect score is not full gene evidence.
Comparing a shape-constrained frozen refit with unrestricted online EM changes
BOTH the prior constraint and the optimization procedure. It does not establish
that one optimizer generally outperforms the other.

OUTPUTS AND VALIDATION
After completion Source report_null20.R to regenerate the compact comparison
figures, checks and null-versus-signal diagnostics. recovery_overview.png compares
both starts; zero_mode_constraint.png uses stems to emphasize discrete masses.
The lower row of the overview omits zero and enlarges the remaining probabilities;
it is not a full density curve. A disconnected enlarged tail view can look like
two peaks even when the full prior is unimodal.

Native/fast agreement was checked for 32 L=1/L=4 fits covering null and signal
genes, with matching iteration counts and differences below 1e-6. See
null20_backend_validation.csv. The broader original-backend checks are documented
in README.md. Software validation is not repeated-simulation statistical calibration.

This is one dataset, one batch order, independent SNPs and a true prior satisfying
the shape constraint. Treat recovery differences as descriptive for this scenario.

The ZIP stores completed outputs under example_results_null20, so rerunning
run_null20.R creates a separate results_18000_null20 directory. It excludes large
per-batch checkpoints and compiled binaries. The original local checkpoints remain.

SAVED REAL-DATA FITS
The bundle also includes script/analysis_slider_em/10_refit_saved_slider_prior.R.
This reads existing RCC iteration-001 full per-gene checkpoints without gene
refitting. It reconstructs LAST-COORDINATE relative likelihoods using each fit's
actual prior and saved posterior counts, including forced/null SNP offsets.
Those are not necessarily exactly the final-partial-residual likelihoods used
in the simulation. See README_frozen_prior_refit.txt for the equations and scope.
Latest real RCC files were not locally available; the saving code was inspected
and extraction was tested on native fits and checkpoint fixtures.

COMPLETED RESULTS
All 60 batches completed, with 35,926 true causal effects in 14,400 signal genes.
All 36,000 multi-effect fits converged within 200 iterations. Of the 18,000 L=1
fits, 947 needed more than 200 iterations; the maximum was 460, within the 2,000
budget. The fast backend continues the same loop instead of restarting at 200.

Total variation distance to the generating prior (smaller is better):
                                      NPMLE start    Zero-mode start
Raw L=1 estimate                         0.16155          0.05136
Floored start                            0.15359          0.05271
After 60 minibatch updates               0.16030          0.05206
Pooled posterior counts                  0.15226          0.04975
Average of last 20 updates               0.15431          0.05414
Extra L=1 variance-refresh pass          0.16878          0.05551
Frozen likelihoods, unrestricted refit   0.19136          0.19098
Frozen likelihoods, zero-mode refit      0.04265          0.04263

Thus the single minibatch pass retained initialization dependence. The
unrestricted frozen refit was worse than either online result; the zero-mode
frozen refit was better than either online result. This comparison supports
examining the shape constraint for this true unimodal prior, not a general
claim that SQP/frozen refitting is superior to EM. In the earlier all-QTL run,
online errors were 0.12103 and 0.04761, versus 0.16030 and 0.05206 here.

All four fitted effect variances remained positive, including in null genes.
This does not mean four detected QTLs per gene. The update includes weak
components whose posterior counts can closely resemble the current prior.
Null genes were retained in fitting; they were not excluded using simulation truth.
