# GTEx enrichment with SNP-level SuSiE-MIX

For explicit segmental duplication exclusions, use the [four-method masked analysis](SEG_DUP.md). The instructions below describe the earlier unfiltered workflow.

This release uses the original additive scan, weighted MIX round 018, and the verified Slider enrichment run `8f79c76c10da0bff72ac3bb867abdb24`. The historical raw fits stay in place. The paired report reuses archived Slider scores and per-locus PIP bins, avoiding a full read of the two fixed-prior scans. It does not refit any model. Keep the original scan and metadata paths intact. Run this workflow once instead of repeating the two-model MIX pilot and array.

## RCC execution

Upload `enrich_mix18.zip` to the project with the earlier project tools already installed. The new top-level directory isolates this release. It relies on existing GTEx inputs and the original additive and MIX analysis helpers found in the RCC inventory. Set `GTEX_DATA_DIR` only if those inputs have moved.

```bash
cd /project2/mstephens/wdenault/susie_mix
unzip -n enrich_mix18.zip
bash enrich_mix18/run.sh preflight &&
bash enrich_mix18/run.sh pilot
```

Preflight checks code integrity, manifests, markers, source presence and tracks. It does not submit jobs. The pilot runs on a compute node. Look under `enrichment/comparison/mix18/logs/` for the message `Pilot passed`. After that confirmation run

```bash
bash enrich_mix18/run.sh full
```

The default array uses 32 workers with up to six concurrent jobs on caslake. Each requests 64 GiB, two CPUs and 23 hours. Adjust `MIX_WORKERS`, `MIX_PARALLEL` or `MIX_ACCOUNT` before submission. A report job depends on successful workers. When all workers have stopped, the same full command retries missing chunks and submits a new report. Scan inputs must stay immutable between attempts. Keep the extracted release unchanged. The expression matrix loads once per worker, PLINK reconstructs dosage LD for active regions, and existing completed chunks are reused. The packaged phenotype helper omits one redundant reread of each baseline file already checked in the join. It leaves all genotype and expression processing intact.

Transfer `enrichment/comparison/mix18/<key>/review.zip` when the report finishes. The key uses the code and input signatures. Keep the complete tables and checkpoints under `summary/susie_mix/iteration_018_snp/<key>/` on RCC. They include all successful MIX–additive pairs, their coding shares, CS members, overlap pairs and gene/tissue exclusions. The report ZIP contains the matched comparison and separate totals for MIX versus additive on that matched support.

## Interpreting the report

- **Support.** Read `support.csv` and `omissions.csv` first. The two archived Slider priors have the same 398,256 comparable gene–tissue regions and 838,081,571 tested SNP occurrences. Their source audit required matching SNP sets against additive SuSiE and equal donor counts. Donor IDs were unavailable for full comparison. We match gene, tissue, sample count and SNP count to MIX–additive. The archived data cannot independently reconfirm donor or SNP identities. Each tested SNP can contribute in several tissues and genes.
- **PIP enrichment.** Only complete archived loci are eligible. Every comparable region in a retained locus must match the new analysis. The program checks archived counts against the published cache, fresh additive PIP bins against archived counts per locus and annotation, and all four models' background totals. A mismatch stops pooling. `pip_four_models.csv` uses measured SNP occurrences in each bin, including regions with no CS. Exact PIP one has its own bin. `pip_ge_090.csv` compares the annotated fraction at PIP ≥ 0.90 with the background across all bins. Fold differences are relative to additive SuSiE.
- **Credible sets.** Sum coding probabilities within each MIX component before taking the smallest 95% SNP set. Identical sets count once, overlapping sets from distinct components can share SNPs. The MIX and additive filter uses minimum absolute dosage correlation strictly above 0.50. The archived Slider CSs use their own native predictor LD filter. This is a comparison of reported signals. A uniform dosage-LD audit for all four models would require further raw Slider reads. See the paired simulation for that controlled test.
- **Component summaries.** `cs_four_models.csv` and `cs_by_tissue.csv` give equal weight to each CS. They use all matched regions, irrespective of locus completeness. The full score sums alpha times annotation across the entire tested window, including variants outside the CS. Lead scores omit ties. `cs_shared_regions.csv` averages scores within regions before pairing regions with sets from all four methods. This is a region comparison and does not assert one-to-one signal matching.
- **Interpretation.** The binary tracks are 100-way phastCons elements, pooled DNase clusters and segmental duplications in GRCh38. Segmental duplication is a technical context annotation. Greater enrichment need not imply better causal identification. The common background does not adjust for MAF, LD or TSS distance. Pointwise normal 95% intervals use locus-clustered ratio influence functions with the same clusters for both methods. No multiplicity correction is applied. Coding shares describe allocation of posterior mass and have no calibrated lfsr interpretation.

## Local checks

Use `Rscript --vanilla enrich_mix18/test_archive.R` from the original project root to check the verified archive and matched denominator arithmetic with a duplicate additive negative control. The control is synthetic. No MIX estimate can be obtained without the round 018 fitted objects. Rebuild the release with `python3 script/enrichment/mix18/build.py` from the local source checkout.
