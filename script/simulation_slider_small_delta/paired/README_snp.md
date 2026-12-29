# SuSiE-MIX at the SNP level

Use this bundle for a new paired run. The same MIX fit generates two summaries.
The main curves use 95% sets formed after summing additive, recessive and
dominant alpha within each component and SNP. The old column-first results
are used for archived consistency checks. The fitted prior is unchanged.
Coding shares describe posterior mass within a CS. They are not tests of
non-additivity. The new output directory is separate from earlier runs.

## Start with the matched comparison

Open `summary/mix_purity_contrasts.csv` after the report completes. Each row
compares **left minus right** in percentage points with a paired 95% interval
using the same 200 replicate blocks in the full run. The columns include the
numerators and denominators on each side. A blank coverage estimate means no
sets survived the filter. The pilot contains one block and cannot estimate
Monte Carlo uncertainty.

- `original_cells` matches the earlier 49,600 uniform-prior phenotypes.
  `additive_cells` isolates the 6,400 new additive controls.
  `all_cells` pools both. Exact cancellation in LD excludes a phenotype
  from all arms together.
- Check `mix_coding_native` against `additive` to reproduce the old result.
  Check `mix` against `additive` for the proposed SNP-level summary.
- Compare `mix` with `mix_coding_first` to isolate CS formation order under
  the **same dosage LD rule**. Compare `mix_coding_first` with
  `mix_coding_native` for the change from native coding-column purity to
  dosage LD and deduplication of identical biological SNP sets. Those two
  differences add to the total change in MIX. Their uncertainty intervals
  must be estimated on paired draws and cannot be added.
- `all` uses no LD filter. `gt50` through `gt99` retain sets strictly above
  that percentage. The archived coding-column rule is reported only for
  thresholds at or above 0.50.

## Interpreting the MIX audit

- For stratified results use `mix_dosage_pooled.csv` and `mix_dosage_by_k_pve.csv`. Compare
  `mix` and `mix_coding_first` with `additive` at `all` (no purity filter)
  and at `gt50` through `gt99` (strict minimum absolute dosage LD above
  the stated percentage). Each biological SNP set is counted once per fit.
  Both Slider arms use this same dosage LD here. Gain and paired 95% limits
  are in percentage points relative to additive SuSiE. The power denominator
  always includes every causal SNP. Coverage uses only retained sets.
- `mix_native.csv` reports the old column-based purity and the SNP-first
  purity side by side, on the proportion scale. These differ in both CS
  construction and LD. `mix_overlap.csv` counts MIX CSs with any overlap
  and summarizes coding shares and best-match Jaccard coefficients.
- `mix_comparison.rds` keeps cell counts, the original native performance
  and CS-level coding masses. Missing purity in a large rejected set means
  an observed pair already failed the 0.50 rule. Unfiltered counts include
  these sets. `archived_uniform_checks.csv` uses the historical MIX rule.
  The three-arm Slider accounting below remains a separate analysis.
- A large gain before filtering can reflect diffuse sets covering causal
  variants by chance. Check CS size, coverage and recovered causal SNPs
  together. The simulation uses a fixed coding prior. The real GTEx MIX
  scan uses the learned iteration-18 prior.
