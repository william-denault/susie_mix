# First informed-slider summaries: iteration 001

Upload this whole directory to `script/analysis_slider_em` in the RCC project.
The defaults read
`results_slide_prior_smooth_em_2026-11-19/iteration_001/results/gene_NNNNNN.rds`
and the original additive fits in `results/GENE.rds`. The indexed files are
mapped to gene symbols using the run's `inputs/genes.csv`; their tissue fits
are inside the checkpoint's `tissues` list. Completed `iteration_cap` fits are
included and retain their nonconvergence flag. QC-skipped tissues are audited.
The older `GENE.rds` tissue-list format is also supported when `results_root`
is explicitly changed. `SUSIE_SLIDER_RESULTS_ROOT` overrides the default root.
They never modify the original results or run another EM prior update.

For the three summaries in a single Midway3 job, upload the updated scripts
and `job/summarize_slider_em_001`, then submit:

```bash
sbatch /project2/mstephens/wdenault/susie_mix/job/summarize_slider_em_001
```

The job uses `pi-dfreedman`, partition/QoS `caslake`, 40 GB, one CPU and 23 hours.

## Checkpointing and restarting (2026-11-28 update)

Each of 01, 02 and 03 saves an atomic checkpoint **after every gene** under
`summary_slider_em/iteration_001/checkpoints/<stage>/genes/`. After a timeout,
submit the same job again. Compatible genes are skipped; the interrupted gene
is processed again. Nothing needs to be deleted. Keep the entire output folder,
including `checkpoints/` and `case_data/`.

Compact RDS/CSV summaries are published at startup, at completion, and after
100 newly processed genes or 300 seconds (whichever comes first, checked after
each gene). Change `publish_every_genes` / `publish_every_seconds` in settings
if desired. Every gene is checkpointed regardless of this export interval.
`checkpoints/<stage>/progress.rds` records the latest completed gene and counts.
Writers use temporary files followed by same-directory rename; an interrupted
write leaves its previous complete file intact. The Slurm job takes an exclusive
lock for this output directory. Run only one summary writer per iteration,
including when invoking the R scripts directly.

**Upgrading the currently running old job 64099980:** its completed
`delta_summary.rds` and `cross_tissue_summary.rds` are reused directly after
checking settings and the input snapshot. If 03 is interrupted, its already
saved `case_data/*.rds` are validated and reused too. The old version did not
checkpoint its whole gene loop, so its unsaved comparison rows must be rebuilt.
The new 03 reads slider posterior arrays only for selected cases lacking a
usable case file, using 01's CS counts/leads for the other genes. This avoids
repeating many large slider-file reads. Sample IDs/counts are checked for the
selected plot cases; other comparison rows record `not_checked_nonselected`.

Upload `slider_summary_001_resume_rcc_2026-11-28.zip` to your RCC home, then:

```bash
unzip -o ~/slider_summary_001_resume_rcc_2026-11-28.zip -d /project2/mstephens/wdenault/susie_mix
sbatch --dependency=afterany:64099980 /project2/mstephens/wdenault/susie_mix/job/summarize_slider_em_001
```

Use the dependency while that old job is running: it has no writer lock and
cannot acquire the new checkpoint behavior mid-run. The successor starts after
the old job ends, whether it succeeds or reaches its time limit. If the old job
has already ended, submit without `--dependency`. Uploading scripts does not
recover results that exist only in the old R process's memory.

**Partial exploration:** 04 and 05 load the latest committed gene checkpoints,
even if the compact exports lag behind. 04 can plot the delta distributions
before either later stage exists; it skips unavailable cross-tissue/comparison
panels. 05 uses the available comparison cases, including validated case files
from the old unfinished 03. Plot captions and count tables report partial status
and processed/total genes. Counts describe only that subset; gene order can
make it unrepresentative. Before the first gene containing a CS is committed,
04 reports that no CS is available. Re-run the exploration scripts to refresh
figures as more genes finish. Partial plots retain the same two plot subfolders.

Checkpoints validate source size/mtime, analysis settings and upstream CS rows;
03 also checks the additive input. Changed inputs are recomputed on restart.
Use `resume = FALSE` to deliberately recompute every gene (for example to retry
unchanged fits with recorded errors). With `resume = TRUE`, the discovered file
list remains fixed; set `refresh_inputs = TRUE` in 01 to include newly arriving
files, then rerun 02 and 03. Already discovered incomplete files are rechecked
if they change. Completion means all genes in that analysis snapshot have been
handled, including audited errors/skips; it does not certify EM completion or
error-free fits. If you run 02/03 against a partial 01, rerun them after 01 grows;
unchanged gene checkpoints are reused and new genes are added.

Edit `settings.R` once for shared paths and thresholds. From the project root:

```bash
Rscript --vanilla script/analysis_slider_em/01_summarize_delta.R
Rscript --vanilla script/analysis_slider_em/02_summarize_cross_tissue.R
Rscript --vanilla script/analysis_slider_em/03_summarize_comparisons.R
Rscript --vanilla script/analysis_slider_em/04_explore_summaries.R
Rscript --vanilla script/analysis_slider_em/05_plot_cases.R
Rscript --vanilla script/analysis_slider_em/06_plot_clustered_correlations.R
```

Each entry also supports RStudio Source, or explicit CLI arguments:

```bash
Rscript --vanilla script/analysis_slider_em/01_summarize_delta.R /project2/mstephens/wdenault/susie_mix 001
```

Use an RCC compute allocation for reading the large RDS files and GTEx inputs.
The scripts process one gene at a time. The summary steps use base R (optionally
data.table for binding), without requiring the slider package. Plots need
ggplot2 and gridExtra. Expression reconstruction additionally uses data.table,
matrixStats, PLINK2, GTEx inputs, and the existing project files
`script/analysis/fit_mix_expression_plot_utils.R` and
`script/scan_tissue_attempt/get_gene_annotations.R`.
Two-CS expression plots need the installed `susieRSlidePrior` package used for
the informed analysis. Set `slider_library` in `settings.R`, or the environment
variable `SLIDER_R_LIBRARY`, if it is in a private library. Existing `R_LIBS` /
`R_LIBS_USER` settings also work.

## Outputs

All generated summaries are under `summary_slider_em/iteration_001/`:

| Script | Main output | Purpose |
| --- | --- | --- |
| 01 | `delta_summary.rds` and `.csv` | One row per reported slider CS, with CS and lead posterior summaries |
| 02 | `cross_tissue_summary.rds` and `.csv` | One row per unique gene/SNP/target tissue |
| 02 | `cross_tissue_seed_cs.csv` | Original high-purity CSs that nominated each SNP |
| 03 | `comparison_summary.rds` and `.csv`, `selected_cases.csv` | Additive-versus-slider CS counts and selected cases |
| 03 | `case_data/*.rds` | Compact PIP/lead metadata for figures, without the large posterior arrays |
| 01--03 | `checkpoints/<stage>/` and `*_progress.rds` | Per-gene recovery data, work manifest and progress |
| 04 | `plot/*.png`, `plot/joint_delta_all_tissue_pairs.pdf`, CSVs | Overall/tissue delta distributions and all unordered tissue pairs |
| 05 | `plot/one_cs_delta/` | Changed leads with exactly one CS in each model |
| 05 | `plot/additive_1_cs_vs_slider_2_cs/` | Exactly one additive CS and two slider CSs |
| 06 | `plot/joint_delta_correlation_heatmap_clustered.png` | Clustered tissue correlations from the saved matrix |

Only the two requested subfolders are created inside `plot`; distribution
figures are written directly in `plot`. Each generator writes an errors CSV.
`delta_fit_audit.csv` also includes successful fits with **no CS**, convergence,
`fit_status`, skipped-tissue reasons and available online stage/batch metadata.
`delta_file_audit.csv` lists included files, incomplete checkpoints and file
errors. The original per-gene prior MD5 is retained where available.
Every plot attempt is recorded in
its folder's `plot_audit.csv`.

The scripts accept completed genes currently present, even if the overall
iteration is incomplete. A checkpoint with `complete=FALSE` is excluded.
They record included file names, sizes and modification times and check that
these files stay unchanged across 01--03. Newly arriving genes are ignored by
02/03 until you refresh 01 and rerun 02/03, so the cohort remains fixed during an analysis.
If an included fit is replaced, the analysis stops and requires regeneration.
They do not certify iteration completion. A corrupt fit is logged explicitly;
inspect errors before interpreting missing rows.
There is no old `length(out) > 2` filter: genes with only one or two tissues are
included. Missing `alpha_delta` is an error, never an additive fallback.
Reruns resume by default and refresh the named summary/figure outputs. Old case images that are no
longer selected are not deleted; `selected_cases.csv` and the current
`plot_audit.csv` identify the current run.

## Delta and lfsr definitions

For a component `ell` and SNP `j`, delta probabilities are
`alpha_delta[ell,j,] / sum(alpha_delta[ell,j,])`. For a CS, sum the joint weights
over its member SNPs first, then normalize. Thus the CS posterior is conditional
on this component's causal SNP being inside the reported CS; it is not an
unweighted average of SNP deltas. CS lead SNPs maximize that component's
`alpha` among its CS members.

Both lead and CS summaries contain posterior mean/SD, negative/zero/positive
mass, endpoint masses at -1 and +1, and

```text
lfsr = min(P(delta <= 0), P(delta >= 0))
     = P(delta = 0) + min(P(delta < 0), P(delta > 0)).
```

This is lfsr for the **slider parameter**, not the eQTL effect coefficient.
Zero mass counts against either nonzero sign, so a forced delta=0 has lfsr=1.
The threshold is strictly `< 0.05`. All forced SNPs remain in summary 01,
including `lead_delta_forced`, `cs_forced_mass`, `lead_n0/1/2`, and `min_obs`.
Summary generation applies no P-value, forced-status, convergence, read-count,
or sample-size filter. Convergence is retained as metadata. High purity means
saved `min.abs.corr >= high_purity` (default **0.5**, matching the existing
pipeline); unknown purity is not treated as high purity.

## Cross-tissue matching

Each high-purity CS lead nominates a biological SNP **within its gene**. Source
CS records remain in the seeds table, but a gene/SNP is only extracted once per
target tissue, even if nominated in multiple tissues or CSs. No source lfsr or
forced filter is imposed.

Match exact saved SNP IDs, not column indices or genomic position alone. Among
the target tissue's **reported CSs containing that SNP**, choose the largest
component-specific `alpha[ell,j]`. The marginal SNP PIP does not vary across
components, so it cannot determine this choice. Ties go to the smaller
component index, then saved CS order. Target CSs need not pass the stricter
source-purity filter; their purity is retained for later filtering.

| `status` | Meaning of the plotted delta/lfsr |
| --- | --- |
| `ok` | Posterior values from the selected containing CS |
| `forced_delta_zero` | NA; the saved raw delta and lfsr remain in `*_raw` |
| `not_in_reported_cs` | NA, as requested, even though the SNP passed QC |
| `forced_delta_zero_no_cs` | NA; both conditions apply |
| `snp_absent_after_qc` | NA; SNP absent from that tissue's fitted predictor map |
| `tissue_missing` | NA; no saved tissue fit |
| `tissue_skipped` | NA; checkpoint records a QC/preprocessing skip (see `fit_status`) |
| `fit_error` | NA; unreadable/invalid fit or a saved tissue failure |

`passed_qc`, `in_reported_cs`, `delta_forced`, `alpha`, `pip`, genotype counts,
selected component/CS and purity are separate columns. QC absence is inferred
from absence in the saved fitted SNP list, not a newly rerun QC analysis.
The default tissue universe is the union of observed fits and the prior table;
set `tissues` explicitly if you need other missing tissues represented.

## Explore without rereading fits

Use `04_explore_summaries.R` as the editable playground. It loads compact RDS
summaries (or assembles the latest per-gene checkpoints) and exposes `results`, `lfsr_counts`, `P1`, `P2`, `P_density`,
`pair_data` and `P_joint` for interactive use. Change `exclude_forced`,
`high_purity_only`, `keep_tissues`, `joint_significance` (`none/either/both`),
and the selected `tissue_x` / `tissue_y` there.

By default, a joint tissue-pair panel uses SNPs nominated by a high-purity CS
in **either member of that pair**, requires finite deltas in both tissues, and
does not filter lfsr. Set `joint_seed_in_pair = FALSE` to include SNPs nominated
only in a third tissue. `joint_min_target_purity` can screen target CSs.
The PDF includes an explicit empty panel for pairs with no eligible SNPs.
`joint_delta_pair_counts.csv` reports pairwise sample sizes and descriptive
correlations; repeated SNPs within a gene are not counted twice for a pair.
With `write_all_tissue_pairs = TRUE` and `write_pair_pngs = TRUE` (the defaults),
04 also writes one `joint_delta_<tissue1>_vs_<tissue2>.png` directly in `plot/`.
Spaces and filename punctuation are replaced by underscores; the count CSV's
`png_file` column maps each pair to its filename. `keep_tissues` restricts both
the PDF and PNG exports. Empty pairs still get an explicit empty panel. Rerunning
overwrites matching filenames; set `write_pair_pngs = FALSE` for PDF-only export.

The same export also writes `joint_delta_correlation_matrix.csv` (Pearson r),
`joint_delta_pair_n_matrix.csv` (number of displayed gene/SNP pairs), and
`joint_delta_correlations.rds` with both matrices, pair details, filters and
progress. In RStudio use `joint_correlations$correlation` and
`joint_correlations$n_pairs`. With `keep_tissues = NULL` and 27 observed tissues,
the matrices are 27 by 27; CSVs have an additional first column for row labels.
Off-diagonal correlations use exactly the observations selected for each panel,
including its lfsr, seed, missing/forced and target-purity rules. They are NA with
fewer than three observations or zero variance. The correlation diagonal is 1
by convention and the count diagonal is NA. Pair-specific filtering means the
gene/SNP subset can differ between entries; this is a descriptive correlation
matrix and need not be positive semidefinite.

Run `06_plot_clustered_correlations.R` to plot the existing correlation CSV
without rereading fits or regenerating the tissue-pair plots. It clusters using
average linkage and dissimilarity `1 - r`, then applies one leaf order to both
axes. The sequential plasma colour scale spans the observed off-diagonal
correlations; the self-correlation diagonal is white and excluded from that
range. The input correlations are unchanged. This groups tissues with high
pairwise slider correlation; it does not cluster Euclidean distances between
their full correlation profiles. The pair-specific observations make this an
exploratory grouping. Automatic colour limits can differ between runs; inspect
the legend when comparing figures.

06 also saves the reordered matrix, tissue order, clustering object and input
CSV MD5 in `plot/`. Set `heatmap_tissues` to restrict the figure. Undefined
pairwise correlations require choosing a complete subset; the script does not
impute correlations. In RStudio the plot is `P_heatmap_clustered` and the
clustering is `tissue_cluster` (use `plot(tissue_cluster)` to inspect its tree).

## Case figures

`one_cs_delta` selects **all** gene/tissue pairs with exactly one reported CS
in each model and different biological lead SNPs. No lfsr or delta-sign screen
is used for selection. It also produces lead-distance histograms and a
distance-versus-PIP plot split by negative/positive/zero slider lead delta.
Distance is absolute physical distance between the additive and slider leads,
on the same chromosome. Invalid coordinates remain NA.

`additive_1_cs_vs_slider_2_cs` includes all one-versus-two CS cases, independent
of whether one slider lead agrees with the additive lead. Both top panels use
marginal SNP PIP and draw each SNP once, assigning overlapping members to their
highest-alpha containing CS. CS labels identify the strongest assigned member.
Both panels annotate delta using the **saved slider posterior for that SNP**:

- lfsr **< 0.05**: a filled blue--white--red circle (negative--zero--positive);
- lfsr **>= 0.05**, or unavailable: a solid black circle.

The additive model has no nonzero-delta posterior of its own; using the same
slider annotation on both panels makes PIP changes easy to compare. SNPs
outside every slider CS have unavailable delta annotation. The PIP-row tables,
including CS assignments, are stored in each compact case RDS.

The one-CS bottom panels show normalized expression versus each model's lead
genotype, as in the previous EM figures. For two slider CSs, the bottom panels
show expression adjusted for the other lead using a new **joint two-SNP slider
fit** (`L=2`, `standardize=FALSE`, saved `min_obs`, same delta grid). The fitter
integrates delta using the latest tissue prior. It does not update that prior.
This restricted regression can allocate effects probabilistically across the
two leads; it is an exploratory adjustment, not a refit of the full locus.

```text
adjusted expression for SNP 1 = y - contribution of SNP 2
contribution of SNP 2 = g2 * E(beta2) + I(g2 = 1) * E(beta2 * delta2)
```

The calculation uses the package's joint posterior coefficient extraction,
preserving dependence between beta and delta. It leaves the response intercept
in place. The x-axis always displays observed **0, 1, 2** genotypes in the
pipeline's global minor-allele orientation, not delta-transformed predictors.
Identical leads, perfectly correlated genotypes, reconstruction mismatches, or
nonconverged regressions produce an explicit plot error.

By default, the latest prior comes from
`results_slide_prior_smooth_em_2026-11-19/latest_priors.csv` **at plotting time**.
The legacy `online_latest_priors.csv` name is supported for older runs.
Set `prior_file` to a frozen CSV if you want a particular learned prior instead.
It may differ from the prior used in a particular iteration-001 online fit.
The plotting script reads it once, copies the full table into
`regression_priors.csv`, and records its source, timestamp and MD5. Each two-CS
case also saves coefficients, package version and provenance in a small
`*_regression.rds`. Top-panel posteriors always remain those of iteration 001.

Set `expression_plots = FALSE` for PIP-only case figures without GTEx data.
`max_cases` can limit a first trial. To reproduce the earlier EM association
screen, set `association_threshold = 5e-8`; the default is no screen.
The new checkpoints do not save marginal P-values; comparison cases use the
baseline's `min_pv` when available and record `min_pv_source`, otherwise NA.
`exclude_forced = TRUE` in `settings.R` filters case figures (either slider lead
for two-CS cases), while the separate playground switch controls distributions.

## Local validation

```bash
Rscript --vanilla script/analysis_slider_em/tests/test_slider_analysis.R
```

Tests cover zero-mass lfsr, overlap assignment, exact threshold colouring,
forced/no-CS/QC-missing tissue values, deduplication, case selection, empty and
nonempty tissue pairs, snapshot handling, and plotting. They also run a real
two-SNP slider regression and the complete four-panel path with synthetic
transported GTEx data, checking coefficient contributions and sample alignment.
Checkpoint tests cover indexed gene IDs, `tissues` extraction, iteration-capped
fits, QC skips, excluded partial files, new arrivals and changed included fits.
Restart tests simulate interruption in each stage, verify that completed genes
are skipped without duplicate rows, plot partial summaries, reuse legacy completed
stages and case files, and recover from a corrupt gene checkpoint. Atomic-write
tests verify that a failure before rename leaves the preceding output readable.
No iteration-001 production fits or RCC GTEx inputs were available locally, so
the production data run remains to be performed on RCC.
