Copy all of compare_prior_densities.R into RStudio on RCC and run it.
Edit the settings in the final block. No bundle or new SuSiE scan is needed.
The script uses the existing report reader and convergence-checked mixsqp helper
from the native L=1 run. It requires mixsqp and ggplot2 in the analysis library.

Models
- Smooth: truncated normal kernels centred at 33 points, common SD 0.15,
  plus a continuous uniform density. May be multimodal.
- Unimodal: mixtures of continuous two-piece normal kernels sharing a mode,
  with separate left/right scales 0.125, 0.30, 0.75, plus a uniform density.
  Selects the best accepted candidate among 33 modes on [-1,1].
  Set unimodal_modes=0 to impose a mode at additivity. Symmetry is not imposed.

The original likelihoods and frozen SuSiE variance estimates are reused.
Each kernel is integrated over cells around the 17 saved delta points. If B
contains these cell probabilities and L the saved row-scaled likelihoods, the
kernel likelihood matrix is M=L B. This approximates the continuous likelihood
as constant within each cell. Denser kernels do not add likelihood evaluations.
This is a pure continuous-density model; it does not estimate a point mass at 0.
The two basis families are not nested, and their widths are user choices.

The p cutoff screens each gene using its minimum additive p-value; all SNPs
remain averaged within a retained gene's likelihood. NULL uses all eligible
genes. Estimates with a cutoff describe the selected gene set.

Outputs: a timestamped directory below the run's density_comparison folder.
prior_densities.png/pdf: fitted densities, no initialization blend applied.
starting_priors_17.png/pdf: corresponding 17-point initialization probabilities.
starting_prior_smooth.csv / starting_prior_unimodal.csv: tissue and w_01..w_17.
delta_grid.csv maps these columns to delta=-1,-0.875,...,1.
weights.csv contains fitted cell mass and initialization weight in long format.
diagnostics.csv and profiles.csv report acceptance and mode-search results.
density_comparison.rds contains settings, row IDs, fitted curves and plots.

Starting priors use 95% fitted cell mass + 5% discrete-uniform mass by default.
This small blend is an initialization heuristic, not part of density fitting.
Empty, flat or unaccepted fits receive explicitly labelled UNIFORM FALLBACK
starting priors, with no fitted density shown. An incomplete mode search is
flagged, and the chosen mode is only the best accepted candidate.

Local validation (2026-11-19): passed with actual mixsqp on synthetic matrices
and the existing small native SuSiE L=1 test fixture. Checked density integrals,
unimodality, L(Bw)=(LB)w, strict p filtering, empty/flat groups, convergence,
positive normalized 17-point exports, file schemas and plot rendering.
The full RCC/GTEx matrices were not available locally and were not evaluated.
