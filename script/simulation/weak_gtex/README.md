# GTEx LD simulation of weak effects and CS purity

The main question is whether the extra high-purity sets recover distinct causal SNPs. In the archived GTEx comparison, 23,895 high-purity additive sets became 25,875 Slider sets. This is an 8.29% difference in set counts. The simulation measures counts, power, coverage and false detections separately.

## Start on RCC

Upload `weak_gtex.zip` to the existing project root on Midway3. The launch script loads R/4.2.0 and gsl, checks all bundled files, isolates the R library and limits numerical threads to one. Keep the original fixed-prior scan in place.

```bash
cd /project2/mstephens/wdenault/susie_mix
unzip -n weak_gtex.zip
bash weak_gtex/run.sh preflight && bash weak_gtex/run.sh pilot
```

Preflight reads the frozen scan manifest, settings, gene-specific iteration settings, priors, PLINK metadata and gene annotation. It can install the bundled SuSiE source in a private library if the previous exact version is unavailable. No network download is needed. The six pilot workers each fit a null and four non-null cells at each sample size. Inspect timing and validation after the report runs.

```bash
bash weak_gtex/run.sh status pilot
cat summary/simulation/weak_gtex_v1_pilot/COMPLETE
cat summary/simulation/weak_gtex_v1_pilot/cost.csv
```

Launch the full simulation with the following command. The pilot and full runs are independent. The full run repeats all pilot cells. The default array limit is 16 simultaneous workers.

```bash
bash weak_gtex/run.sh full
bash weak_gtex/run.sh status full
```

- Workers are single-core tasks on caslake with 24 GB and 12 h per attempt. The default account is pi-dfreedman. Set WG_ACCOUNT or WG_PARALLEL before launching to override these. Pilot cost projects the mean run time by sample size, null status and iteration policy, including PLINK loading. Six loci give a rough estimate. Queue time and the last slow workers add to ideal elapsed time.
- Before launch, allow roughly 400–900 worker hours for the full run. Earlier RCC report 65717571 recorded 898.6 hours for 56,000 four-method cells. Local single-thread synthetic timings at 2,000 SNPs averaged 13.6 seconds for three fits in 12 cells under the shorter policy. The longer policy, larger loci, LD checks and a different computer all affect this estimate. Use the pilot projection when available.
- See `simulation/weak_gtex/v1_full/jobs.log` and `worker_JOBID_INDEX.log`. The report runs after the array ends and refuses incomplete results. A new run refuses an existing directory. After all previous workers and the report have stopped, use `bash weak_gtex/run.sh resume full` for incomplete loci, or `resume pilot` for the pilot. Published three-cell blocks can be reused. A finished worker has a complete.rds file. For a separate rerun, set `export WG_ID=v2` before every command in that shell. Resume uses the saved plan. Never resume a live array.
- Optional validation with synthetic genotypes uses `bash weak_gtex/run.sh test`. This runs the real fitting routines in a temporary directory, without GTEx donors or Slurm submissions.

## Study design

Each of 400 replicate draws samples one autosomal gene with replacement from protein-coding genes represented in the frozen GTEx scan. The PLINK window is 500 kb either side of the TSS. The script extracts real GTEx v8 hard calls, requires complete calls and global MAF above 0.05, orients by global minor allele, and excludes HWE P values below 1e-8. It draws 500 donors and takes nested subsets of 150 and 250. As in the scan, predictors must be variable with at least five minor allele copies in that donor subset. Donor identifiers, genotypes and expression vectors stay in worker memory or private temporary storage.

Causal SNPs have at least five observations in each genotype class at n = 150 so that the same variants can be used for all three sample sizes. This favors common causal SNPs. Sparse SNPs remain available as predictors. The tissue label chooses a frozen NPMLE prior only. Tissue assignments are balanced over 21 tissues, excluding Kidney, Ovary, Prostate, Testis, Uterus and Vagina. Donors are sampled across the genotyped cohort.

- One true null per sample size has K = 0, PVE = 0 and no defined delta.
- Each of K = 1, 2 and 3 is crossed with total genetic PVE 1%, 2%, 5% and 10% and common absolute delta 0, 0.10, 0.25 or 0.50. Nonzero delta signs are drawn per causal SNP independently of beta and balanced across pairs of replicate seeds. The design uses 147 phenotypes per locus, 58,800 phenotypes and 176,400 planned fits, including 1,200 null phenotypes. There are 115,200 non-null causal SNP occurrences.
- Within a draw the sample, noise, signs, causal SNPs and prior are shared across matched cells. Genotype contributions use G + delta times the heterozygote indicator. Standardized contributions with signed coefficients are summed and rescaled to the target total genetic variance. Residual noise is independent Gaussian with variance 1 minus target PVE. Exact cancellation of a genetic signal in LD omits the phenotype for every method together and is recorded. The fitted models receive the original unstandardized genotypes.
- The primary Gaussian outcome lives on the analysis scale, preserving true additivity in the delta-zero arm. To assess rank normalization separately, use a new ID and run `WG_ID=rank1 WG_SCALE=rank bash weak_gtex/run.sh full`. This repeats the same draws, passes exp(y) with equal library sizes and a simulated binary sex covariate through the scan's ia_pheno routine, and costs roughly another full run. The rank scenario targets the stated PVE before transformation. Neither arm models count sampling, zeros, real expression or tissue sampling patterns.

## Matching the GTEx fits

The additive call follows the September scan workhorse at 664a9b1f7. All archived additive results predate the change to min_abs_corr = 0.5 at 124fd559f. The earlier workhorse used min_abs_corr = 0 internally. The original job loaded susieR without recording the version. This workflow pins susieR 0.14.2 from the preceding experiments and uses its default additive iteration controls (100 and 0.001). An exact historical package match cannot be verified.

Both Slider arms call the deployed em_fit helper with a cold start, the 17-point grid, min_obs 5, min_abs_corr 0.5 and the gene-specific Slider budget from fit_provenance.csv (100 and 1e-4 or 1,000 and 1e-5). Both use susieRSlidePrior 0.3.0. The first prior places all mass at zero. The second uses the full-precision tissue NPMLE weights from the scan manifest. All three models use L = 10, standardize = FALSE, EM prior-variance estimation and 95% credible sets. Zero versus additive captures any implementation and iteration-setting differences. NPMLE versus zero isolates the change of prior within the same Slider engine. No fits are removed for hitting the iteration cap. MIX and uniform Slider appear only in the separate historical comparison.

## Reading the report

Transfer `summary/simulation/weak_gtex_v1_full/` after its COMPLETE marker appears. Open purity.html and use the following tables. The null appears separately. The pooled non-null power denominator includes every simulated causal SNP occurrence, even if neither method retained a CS. Counts from the balanced simulation are design-specific. The GTEx distribution of true effects is unknown.

- metrics.csv gives the net gain in high-purity CS counts relative to all SuSiE sets retained at the same cutoff, power and differences in percentage points, coverage, mean size, unique gains and losses, and NPMLE versus point-mass power. The native rows use reported purity at strict cutoffs and reconstructed active sets at zero (unfiltered). For large sets the software can subsample columns. At 0.50, exact_native checks all pairs in the fitted coding and dosage checks all pairs on common raw dosage LD. Earlier benchmark simulations also checked very large surviving sets. Under the null, any_cs_pct is the percentage of phenotypes with a false set and power is undefined. Null CS counts and false delta calls in additive cells are separate outcomes.
- cs_transitions.csv distinguishes no baseline set, only low-purity baseline sets, and at least one passing baseline set. It tracks the reverse losses in the last group, low-purity overlaps, strict subsets, coverage and causal recovery. A positive count in the first two strata is possible by construction. Sum all three rows to assess the net. Compare with the GTEx totals of +274, +1,682 and +24 respectively. Low-purity sets are reconstructed from the active additive components. Each overlapping Slider set is counted once.
- paired_no_call.csv requires no CS delta lfsr below 0.05 in either the NPMLE fit or its matched additive-truth NPMLE control. This includes fits with zero retained sets. Selection after fitting makes this comparison exploratory. gain_pp compares NPMLE with SuSiE. change_pp subtracts the gap for the corresponding additive controls. The pilot lacks many matched controls. Use full results for inference.
- Rates and contrasts have pointwise normal Monte Carlo intervals, clustered into 200 sign-balanced replicate pairs. The 0.05 and 0.10 call counts are provided for NPMLE. A blank or NA indicates an inapplicable or undefined measure. At very low event counts the intervals can be unreliable. Study inputs, fitted settings, design, QC, timing, truth and per-cell scores are saved for reproducibility. No individual expression or genotype files are exported.
