from pathlib import Path
import re
import json

ROOT = Path(r'C:\Document\Serieux\Travail\Data_analysis_and_papers\susie_mix')
SOURCE = Path(r'C:\Users\willi\.codex\attachments\03f9e37b-31e1-4362-8e27-7233d72928a7\Pasted text.txt')
OUT = ROOT / 'output/slides_polished'
BUILD = ROOT / 'tmp/slides_polished'
original = SOURCE.read_text(encoding='utf-8-sig')
text = original
frame_re = re.compile(r'\\begin\{frame\}(?:\[[^\]]*\])?\{[^\n]*\}.*?\\end\{frame\}', re.S)
revised_frames = []

def replace_frame(title, replacement, occurrence=0):
    global text
    matches = [m for m in frame_re.finditer(text) if m.group().splitlines()[0].endswith('{' + title + '}')]
    match = matches[occurrence]
    text = text[:match.start()] + replacement.strip() + text[match.end():]
    revised_frames.extend(m.group() for m in frame_re.finditer(replacement.strip()))

replace_frame('Naive approach', r'''
\begin{frame}{SuSiE-mix: a discrete coding model}
\small
Expand the design to include three genetic codings:
\[
 \mx_{\mathrm{mix}}
   = (\mx_{\mathrm{add}},\mx_{\mathrm{rec}},\mx_{\mathrm{dom}}).
\]
\vspace{-0.5em}
\begin{align*}
 \vy &= \sum_\ell\mx_{J_\ell,C_\ell}\beta_\ell+\ve,
 &\ve&\sim\mathcal N(0,\sigma^2 I_n),\\
 \Pr(C_\ell=c)&=w_{tc},
 &\Pr(J_\ell=j\mid C_\ell=c)&=a_{gjc},\\
 \beta_\ell&\sim\mathcal N(0,V_\ell),
 &V_\ell&\geq0.
\end{align*}
Here $c\in\{\mathrm{add},\mathrm{rec},\mathrm{dom}\}$;
$\sum_cw_{tc}=1$ and $\sum_ja_{gjc}=1$.

\medskip
$a_{gjc}$ is the fixed SNP prior within coding $c$ for gene $g$;
$w_{tc}$ is the coding prior learned for tissue $t$.

\medskip
GTEx application: 27 tissues and 18,263 autosomal genes.
\end{frame}
''')

replace_frame('Why weak signals can slow slider-prior EM', r'''
\begin{frame}{EM for SuSiE-mix: posterior counts}
\small
For one tissue, suppress $t$ and let $r$ index outer iterations.

\textbf{E-step.} Fit each gene by IBSS with $\mathbf w^{(r)}$ fixed.
For each component residual, the joint assignment probabilities are
\[
 q_{g\ell jc}^{(r)}
 =\frac{a_{gjc}w_c^{(r)}\mathrm{BF}_{g\ell jc}}
 {\displaystyle\sum_{i,h}a_{gih}w_h^{(r)}\mathrm{BF}_{g\ell ih}}.
\]
\textbf{M-step.} Pool expected counts over active components:
\[
 N_c=\sum_g\sum_{\ell\in\mathcal A_g}\sum_jq_{g\ell jc}^{(r)},
 \qquad
 \boxed{w_c^{(r+1)}=\frac{N_c}{\sum_h N_h}}.
\]
\vspace{-0.3em}
{\footnotesize
$\mathcal A_g$ contains components with $V_{g\ell}>0$.
If the total count is zero, retain the previous weights.
This display assumes no explicit null candidate.
}

\medskip
\alert{Pool component assignment probabilities, not marginal SNP PIPs.}
\end{frame}
''', occurrence=0)

replace_frame('EM for SuSiE mix', r'''
\begin{frame}{EM for SuSiE-mix: fit, update, refit}
\small
For each tissue, initialize positive weights and repeat:
\begin{enumerate}
 \item \textbf{Fit every gene} by IBSS with the current prior.
 \item \textbf{Update all three weights} from pooled posterior counts.
 \item \textbf{Refit}; monitor weight changes and the total ELBO.
\end{enumerate}

\medskip
For multiple effects, this is \hf{variational EM}:
IBSS updates the approximate posterior; the M-step updates the prior.

\medskip
{\footnotesize
Exact coordinate updates increase the ELBO for a fixed model and
gene set. Final fits must use the final prior.

\medskip
This analysis: about 500,000 fits per iteration,
3,000--10,000 covariates per fit; approximately one day per iteration.
}
\end{frame}
''', occurrence=0)

replace_frame('Bayes Factor under slider', r'''
\begin{frame}{Slider posterior: Gaussian update}
\small
For one single-effect update, use the partial residual
\[
 \vr_\ell=\vy_c-\sum_{b\ne\ell}\overline{\boldsymbol\eta}_b,
 \qquad
 \vr_\ell=\mathbf z_{jk}\beta_\ell+\ve.
\]
Here $\mathbf z_{jk}$ is the centered coding $f_{d_k}(\mathbf x_j)$,
with a fixed scale for SNP $j$ across all $k$.
Let $\beta_\ell\sim\mathcal N(0,V_\ell)$, $V_\ell>0$, and define
\[
 S_{jk}=\mathbf z_{jk}^{\mathsf T}\mathbf z_{jk},
 \qquad T_{\ell jk}=\mathbf z_{jk}^{\mathsf T}\vr_\ell.
\]
\vspace{-0.6em}
\begin{align*}
 v_{\ell jk}&=\frac{V_\ell\sigma^2}{\sigma^2+V_\ell S_{jk}},
 &m_{\ell jk}&=\frac{V_\ell T_{\ell jk}}{\sigma^2+V_\ell S_{jk}},\\[0.4em]
 \log\mathrm{BF}_{\ell jk}
 &=-\frac12\log\!\left(1+\frac{V_\ell S_{jk}}{\sigma^2}\right)
   +\frac{m_{\ell jk}^{\,2}}{2v_{\ell jk}}.
\end{align*}
{\footnotesize BF compares with $\beta_\ell=0$ at fixed $\sigma^2$.}
\end{frame}

\begin{frame}{Slider posterior: SNP and coding}
\small
Let $a_j=\Pr(J_\ell=j)$ and
$w_{jk}=\Pr(\delta_\ell=d_k\mid J_\ell=j)$,
with $\sum_j a_j=1$ and $\sum_k w_{jk}=1$.
\begin{align*}
 \mathrm{BF}_{\ell j}
   &=\sum_k w_{jk}\mathrm{BF}_{\ell jk},
 &Z_\ell&=\sum_j a_j\mathrm{BF}_{\ell j},\\[0.5em]
 \alpha_{\ell j}
   &=\frac{a_j\mathrm{BF}_{\ell j}}{Z_\ell},
 &\omega_{\ell jk}
   &=\frac{w_{jk}\mathrm{BF}_{\ell jk}}{\mathrm{BF}_{\ell j}}.
\end{align*}
\vspace{-0.4em}
\[
 \boxed{\rho_{\ell jk}
    =\alpha_{\ell j}\omega_{\ell jk}
    =\frac{a_jw_{jk}\mathrm{BF}_{\ell jk}}{Z_\ell}}.
\]
\vspace{-0.4em}
\noindent
$\alpha$: SNP probability; $\omega$: coding given the SNP;
$\rho$: joint SNP--coding probability.

\medskip
{\footnotesize
Exact for the current single-effect residual; normalize with log-sum-exp.
}
\end{frame}

\begin{frame}{Slider posterior: effects and fitted values}
\small
Within component $\ell$, retain the joint distribution:
\[
 q_\ell(J_\ell=j,\delta_\ell=d_k,\beta_\ell)
 =\rho_{\ell jk}\,\mathcal N(\beta_\ell;m_{\ell jk},v_{\ell jk}).
\]
For $\alpha_{\ell j}>0$, the effect posterior given SNP $j$ is
\[
 q_\ell(\beta_\ell\mid J_\ell=j)
   =\sum_k\omega_{\ell jk}\,
      \mathcal N(\beta_\ell;m_{\ell jk},v_{\ell jk}).
\]
Its contribution to the fitted phenotype is
\[
 \boxed{\overline{\boldsymbol\eta}_\ell
       =\sum_{j,k}\rho_{\ell jk}\,\mathbf z_{jk}m_{\ell jk}}.
\]
\vspace{-0.4em}
IBSS uses this joint average in the next component's residual.

\medskip
{\footnotesize
In $q=\prod_\ell q_\ell$, only components are independent.
Within a component, SNP, coding and effect size remain dependent.
}
\end{frame}
''')

replace_frame('Why weak signals can slow slider-prior EM', r'''
\begin{frame}{EM for the tissue-specific slider prior}
\small
For one tissue, learn $w_k=\Pr(\delta=d_k)$ on the 17-point grid.

\textbf{E-step.} Fit all genes with $\mathbf w^{(r)}$ fixed.
For free SNPs,
\[
 \rho_{g\ell jk}^{(r)}
 =\frac{a_{gj}w_k^{(r)}\mathrm{BF}_{g\ell jk}}{Z_{g\ell}^{(r)}}.
\]
\textbf{M-step.} With the fitted posteriors fixed,
\[
 N_k=\sum_{(g,\ell,j)\in\mathcal E}\rho_{g\ell jk}^{(r)},
 \qquad
 \boxed{w_k^{(r+1)}=\frac{N_k}{\sum_h N_h}}.
\]
\vspace{-0.3em}
Here $\mathcal E$ includes positive-variance components and all free,
non-null SNPs, including those outside credible sets.

{\footnotesize
This maximizes $Q(\mathbf w)=\sum_kN_k\log w_k+\mathrm{constant}$
over $w_k\geq0$, $\sum_kw_k=1$.
}
\end{frame}

\begin{frame}{Slider EM: forced coding and null assignments}
\small
For a free SNP, use $w_{gjk}^{(r)}=w_k^{(r)}$.
A forced-additive SNP uses $w_{gjk}^{(r)}=\ind\{d_k=0\}$,
independently of the learned additive weight.

\medskip
With optional null prior mass $a_{g0}$, the normalizer is
\[
 Z_{g\ell}^{(r)}=a_{g0}
  +\sum_{j,k}a_{gj}w_{gjk}^{(r)}\mathrm{BF}_{g\ell jk}.
\]
{\footnotesize
The sum is over biological SNPs, with $a_{g0}+\sum_j a_{gj}=1$.
Set $a_{g0}=0$ if no null candidate is included.
}

\medskip
Forced and null assignments enter $Z$, but not the learning counts.
Normalize once after pooling, without rescaling individual rows.
If the total count is zero, keep the previous prior.
\end{frame}
''')

replace_frame('Frame Title', r'''
\begin{frame}{Why weak signals can slow slider-prior EM}
\small
With little evidence about $\delta$, a component's posterior
coding probabilities stay close to the current prior.

\medskip
Let $U,I$ denote uninformative and informative posterior-count mass.
If
\[
 \mathbf N\approx
 U\mathbf w^{(r)}+I\widehat{\mathbf w}_{\mathrm{inf}},
\]
then, for $U+I>0$,
\[
 \boxed{\mathbf w^{(r+1)}-\mathbf w^{(r)}
 \approx\frac{I}{U+I}
 \left(\widehat{\mathbf w}_{\mathrm{inf}}-\mathbf w^{(r)}\right)}.
\]
\vspace{-0.3em}
\alert{Uninformative posterior mass reduces the size of the update.}

{\footnotesize
$\widehat{\mathbf w}_{\mathrm{inf}}$: normalized informative counts
at the current E-step. If $I/(U+I)=0.1$, the update is reduced to
about 10\%. This ratio is not the fraction of significant genes.
}
\end{frame}
''')

# Compact spacing applies only inside the revised frames, preserving every
# original slide's global theme and typography.
math_layout = r'''\providecommand{\mathslidelayout}{%
  \small
  \setlength{\parskip}{3pt}%
  \setlength{\abovedisplayskip}{5pt}%
  \setlength{\belowdisplayskip}{5pt}%
  \setlength{\abovedisplayshortskip}{3pt}%
  \setlength{\belowdisplayshortskip}{4pt}%
  \setlength{\jot}{3pt}%
  \setbeamerfont{itemize/enumerate body}{size=\small}%
}
'''
revised_frames = [f.replace('\\small\n', '\\mathslidelayout\n', 1)
                  for f in revised_frames]
for match in list(frame_re.finditer(text))[::-1]:
    old = match.group()
    if any(old.replace('\\small\n', '\\mathslidelayout\n', 1) == f
           for f in revised_frames):
        text = text[:match.start()] + old.replace('\\small\n', '\\mathslidelayout\n', 1) + text[match.end():]

# Optional Overleaf macros may define these already; supply only fallbacks.
macro_line = r'\InputIfFileExists{macro.tex}{}{}'
text = text.replace(macro_line, macro_line + '\n' + r'''% Fallbacks for the slider-model notation when macro.tex is absent.
\providecommand{\ind}{\mathbf 1}
\providecommand{\Normal}{\mathcal N}''' + '\n' + math_layout)

# Scientific source notes stay in source comments, not on the presentation.
source_note = r'''% Mathematical review:
% Standard SuSiE component posterior conventions:
% https://stephenslab.github.io/susieR/reference/susie.html
% Slider formulas and collapsed prior counts cross-checked against
% output/latex/susie_slide_prior_tissue_em.tex, especially its sections
% "Closed-form single-effect updates" and "Tissue-level empirical Bayes".
% The EM slides describe the unfiltered, unregularized batch update;
% purity selection, online damping, or priors require their own updates.
'''
text = text.replace(r'\begin{frame}{SuSiE-mix: a discrete coding model}', source_note + r'\begin{frame}{SuSiE-mix: a discrete coding model}')

def figure_frames(s):
    return [m.group() for m in frame_re.finditer(s)
            if r'\includegraphics' in m.group() or r'\animategraphics' in m.group()]

assert figure_frames(text) == figure_frames(original), 'Figure frame changed'
intro = lambda s: s.split(r'\begin{document}', 1)[1].split(r'\section{Fine-mapping beyond additivity}', 1)[0]
assert intro(text) == intro(original), 'SuSiE introduction changed'

(OUT / 'fine_mapping_slider_polished.tex').write_text(text, encoding='utf-8')
excerpt = ('% Replace the corresponding text-only frames in the Overleaf source.\n'
           '% All original figure frames remain in place in the full revised source.\n\n'
           + math_layout + '\n\n'.join(revised_frames) + '\n')
(OUT / 'revised_math_frames.tex').write_text(excerpt, encoding='utf-8')

# The preview uses the original preamble and only revised text-only frames.
preamble = text.split(r'\begin{document}', 1)[0]
preview = (preamble + '\n' + r'\begin{document}' + '\n'
           + '\n\n'.join(revised_frames) + '\n' + r'\end{document}' + '\n')
(BUILD / 'revised_math_preview.tex').write_text(preview, encoding='utf-8')
(BUILD / 'preservation_check.json').write_text(json.dumps({
    'unchanged_figure_frames': len(figure_frames(text)),
    'unchanged_susie_introduction': True,
    'revised_math_frames': len(revised_frames),
    'full_source': str(OUT / 'fine_mapping_slider_polished.tex')
}, indent=2), encoding='utf-8')
print((BUILD / 'preservation_check.json').read_text())
