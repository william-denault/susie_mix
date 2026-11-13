# Separate slider-prior experiments on RCC

Destination: `/project2/mstephens/wdenault/susie_mix_2tissue`.
The original run remains paused in `susie_mix`; nothing is fitted into its
results directory and no original results, counts, priors or code are changed.
The confirmed held controller at preparation time was **50067418**.

## Two independent studies

| Study | Tissue | Slider grid | Initial probabilities |
|---|---|---|---|
| A | Kidney | -1 to 1, spacing 0.125 (17 values) | Latest **committed** Thyroid prior from the paused workflow |
| A | Blood | Same original grid | The same Thyroid prior, fitted independently |
| B | Kidney | -1.5 to 1.5, spacing 0.125 (25 values) | Regional 25% / 50% / 25% initialization below |
| B | Muscle | Same wider grid | The same regional initialization, fitted independently |

Study B never inherits Study A's learned prior or warm-start fits. Neither
tissue pools posterior counts with another tissue. The four fits have separate
states, convergence histories and result locations. The studies share only
fixed data preparation and a scheduler. The requested folder name is retained;
each study has two tissues, with three distinct tissues cached overall.

Blood was selected as Study A's large-sample, relatively flat comparison.
In the supplied iteration-025/batch-42 history its weights range from
0.01800 to 0.09643, versus 0.00695 to 0.14895 for Muscle and 0.00330 to 0.19093
for Thyroid. The RCC seed is captured from the actual committed state, not from
these rounded values or a possibly older input-prior CSV.

For Study B the endpoints are inclusive and the regions do not overlap:

* `[-1.5, -0.5]`: nine values, each with probability `0.25/9`.
* `(-0.5, 0.5)`: seven values, each with probability `0.50/7`.
* `[0.5, 1.5]`: nine values, each with probability `0.25/9`.

The coding is `g + delta * I(g == 1)`, with genotype values `(0,1+delta,2)`.
Values beyond ±1 allow the heterozygote coding to lie outside the two
homozygotes. The existing rare-genotype rule still forces delta=0 when a
genotype class has fewer than five observations.

## Launch

The old EM must be drained and its controller held. The reported state was
`50067418 PENDING (JobHeldUser)` with no other jobs. Ctrl+C in `status.sh` alone
does not pause an EM run. Setup checks the live queue before capturing the seed.

Upload the ZIP into `/home/wdenault`, then:

```bash
cd /home/wdenault &&
unzip slider_2tissue_rcc_2026-11-12.zip &&
cd slider_2tissue_2026-11-12 &&
sha256sum -c SHA256SUMS &&
bash start.sh
```

This submits one setup job. It creates the new project, snapshots the source
metadata and Thyroid prior, compiles/tests a private extended-grid kernel,
caches expression inputs once, then submits gene preparation and both studies.
You may close the terminal after the job ID is printed.

```bash
tail -n 40 /home/wdenault/slider_2tissue_2026-11-12/logs/setup_*.out
tail -n 40 /home/wdenault/slider_2tissue_2026-11-12/logs/setup_*.err
bash /project2/mstephens/wdenault/susie_mix_2tissue/code/status.sh
```

`sample_sizes.csv` reports expression samples, distinct donors and
genotype-matched donors. The per-evaluation `audit.csv` records actual per-gene
sample sizes after QC. Kidney is not a large-sample GTEx tissue.

## What is accelerated

1. Full expression/library counts are read once. Library sizes still use **all**
   expression rows; normalization, sex adjustment, ranks, SNP orientation,
   MAF/HWE filters, sample matching and cis windows match the existing workhorse.
2. PLINK extraction and tissue-specific X/y preparation are cached once per
   gene. Every later evaluation reads its frozen cache, rather than the full
   GTEx expression matrix or calling PLINK again.
3. Same-arm, same-grid fitted states are used as warm starts. Study A starts
   from Thyroid *weights*, not Thyroid per-gene fitted models. Study B starts
   fresh on its different grid; no incompatible 17-to-25-point warm start is used.
4. The full-cohort EM map uses posterior slider counts, with the original
   exclusions for zero-variance components, forced-additive SNPs and null
   columns. No credible-set, P-value or expression-signal filter is introduced.
5. Restartable SQUAREM method-3 extrapolation is applied outside that map.
   Two ordinary EM evaluations construct the extrapolation. A third evaluates
   and stabilizes it. Step lengths backtrack to keep valid nonnegative weights;
   unfavorable proposals fall back to the two completed ordinary EM steps.

The safeguard uses the summed per-gene **variational bound**, not the exact
joint likelihood. At a fitted q, the ordinary prior M-step changes the bound
by `sum(counts * log(new_weights / old_weights))`; this gives the stabilized
candidate bound without a fourth data-wide fit. It must not be worse than the
ordinary-EM fallback. A subsequent warm-start refit is checked against that
bound. This is a safeguarded implementation of SQUAREM's method-3 formula,
not a call to an unmodified `SQUAREM::squarem()` around stochastic batches.
Inner SuSiE optimization is approximate; speed or identical local optima are
not guaranteed. Each gene fit must report convergence before its counts enter
an update. The probability vector, all trials, acceptance/fallback decisions,
objective values and map counts are recorded.

Default limits per independent experiment: 30 accepted SQUAREM cycles or
120 full-cohort map evaluations (a final refit is allowed beyond the limit).
Convergence requires two successive cycle-start checks with maximum
`abs(EM(weights)-weights) <= 1e-5` and M-step bound gain per gene `<= 1e-6`.
Reaching the budget is labelled `evaluation_limit`, **not** `converged`.
A final fit at the reported prior is retained in either case.

## Scheduling and restart

One gene/tissue per fit job; preparation handles the cached tissues for one
gene per job. Up to 298 workers, subject to the total **300-user-job budget**.
The held original controller, setup/controller jobs and other jobs count toward
that budget. Refill is eligible every minute. Long observed runtimes are
submitted first, initially using the old workflow's saved estimates and later
the observed experiment times. This ordering does not exclude fast or slow genes.

The original queue-retry and positive-submission-receipt handling are retained.
An ambiguous submission is not blindly repeated. Input checksums and validated
receipts prevent completed genes from being rerun. Three failed gene attempts
stop with the original error preserved; genes are never silently dropped.
Only current-evaluation task receipts are scanned for active assignments, so
old task directories do not accumulate polling overhead.

If no experiment jobs remain and there is no `ERROR.json` or unresolved
`pending_submission.json`, resume with:

```bash
python3 /project2/mstephens/wdenault/susie_mix_2tissue/code/run.py launch \
  /project2/mstephens/wdenault/susie_mix_2tissue
```

After a model/data error, inspect `ERROR.json` and its controller/worker log
before resuming. Do not delete results or blindly clear submission receipts.
Original-EM resumption is separate: the original held controller can later be
released with `scontrol release 50067418` after confirming it is still that
workflow's controller. This bundle never releases it automatically.

## Files and storage

* `seed/`: committed Thyroid prior, old prior history, source state and gene/
  tissue cohort metadata. The supplied snapshot was at stage196, iteration025
  after batch42; batch43 workers were complete but its update was not committed.
* `cache/expression/`: original normalization inputs by gene, prepared once.
* `cache/prepared/`: frozen genotype/phenotype data, shared by both studies.
* `studies/A_thyroid_start/{Kidney,Blood}_thyroid_start/`: independent A results.
* `studies/B_wide_grid/{Kidney,Muscle}_wide/`: independent B results.
* Each experiment has `latest_prior.csv`, `prior_history.csv`, `status.json`
  and, on completion, `FINAL.json` pointing to the retained final gene fits.
* `prior_history.csv`: the initialization (cycle 0) and accepted probability updates, with study, tissue, cycle,
  method, step length, stage and evaluation count.
* `evaluation_history.csv`: all evaluated EM maps, including rejected trials,
  bounds, residuals and wall time. One SQUAREM cycle is not one gene scan.
* `evaluations/eval_*/`: frozen inputs, receipts, audit/counts and current fits.
* `code/plot_convergence.R`: short RStudio plotting script.

Full fitted objects are retained only while required for an active fallback,
warm start, current evaluation or final results. Older fit files are removed
automatically **inside this new project only**. Inputs, counts, histories and
diagnostics are retained. No cleanup touches `susie_mix/results_slide_prior_em`.

The caches and retained fits are real data and need disk space; the new folder
is not a scripts-only backup. GTEx inputs remain in `/project2/mstephens/gtex`.
R 4.2.0, the original R packages, and a C++ compiler available to `R CMD SHLIB`
are required. Source package versions are checked. The private kernel is built
under this project's `lib/`; installed R packages are unchanged. Only finite
grid validation in the experiment's R process and its equivalent native kernel
are extended to ±1.5. The continuous-slider optimizer is not changed.
The native source derives from `susieRSlidePrior` 0.3.0 under BSD-3-Clause;
its original copyright attribution is in `LICENSE_native`.

## Method references

* Du and Varadhan, SQUAREM: <https://www.jstatsoft.org/article/view/v092i07>
* Package documentation: <https://cran.r-project.org/web/packages/SQUAREM/index.html>
* GTEx v8 atlas/sample design: <https://pmc.ncbi.nlm.nih.gov/articles/PMC7737656/>

See `VALIDATION.md` for the performed numerical and workflow checks. RCC-only
input counts, compilation and package compatibility are also checked by setup
before fitting experiments.
