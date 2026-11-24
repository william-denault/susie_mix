Four closing Beamer slides: L=1 as a fallback initialization for slider-prior learning.

To append to the supplied deck:
1. Put frames.tex beside the main .tex file.
2. Add \input{frames.tex} before the FIRST \end{document}.
The frames use the existing mathslidelayout, hf, vy and susie macros.
preview.tex contains the supplied preamble and only these four new frames.

Scientific scope:
- One native SuSiE slider L=1 fit per gene and tissue under uniform slider weights.
- Estimate residual/effect variances to convergence, then freeze them.
- Integrate effect size and average SNP likelihoods using fixed SNP prior weights.
- One matrix row per gene; one mixsqp optimization across genes per tissue.
- Concavity applies to the fixed-likelihood mixture-weight objective.
- The fitted prior is an exploratory initialization for the full L=10 model.
- A 20% uniform blend guarantees minimum starting mass 1/85 on the 17-point grid.
- These are plug-in likelihoods, not joint re-estimation of variances and mixture weights.

Checked against the native L=1 susie_fit.R and l1_core.R in this repository.
All four new frames compile with the supplied preamble, with no overfull boxes
or missing-character errors, and were visually reviewed. The local preview
uses the theme's font fallback because Fira Sans/Mono are not locally available.
The supplied preamble also emits existing algorithm.sty/obsolete-option warnings.
