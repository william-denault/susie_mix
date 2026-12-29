# Private GTEx figure inputs

This is the source-data path for the eleven case studies. The transfer kit contains code and aggregate checks only. The extraction reads the original NPMLE and SuSiE 1.0 fits, reuses the scan's frozen expression inputs and genotype extraction, and writes new data tables in a private directory. There is no model refitting.

In WinSCP, upload the ZIP as a binary file from the local project root to the Midway project root. Confirm that both panels show the same filename and size. The working directory on Midway must be the directory that contains the ZIP.

    cd /project2/mstephens/wdenault/susie_mix &&
    ls -lh case_inputs_04.zip &&
    unzip -tq case_inputs_04.zip &&
    unzip -n case_inputs_04.zip &&
    sha256sum --quiet -c case_inputs_04/SHA256SUMS &&
    JOB=$(sbatch --parsable case_inputs_04/run.sh) &&
    echo "$JOB"

The commands stop before submission if the archive is absent or inconsistent. The launcher uses the original project account and partition. Existing jobs and their outputs are unaffected.

After completion check

    tail -n 12 "case_inputs_04/run_${JOB}.log"
    (cd "summary/analysis/case_inputs_04_${JOB}" && sha256sum -c SHA256SUMS)

The output is controlled-access GTEx data. The point file has no donor names, identifiers or record-order linkage. It still contains original individual observations, including small genotype groups. Keep it in an authorized GTEx workspace and out of the general collaborator archive. The access conditions for the original data apply. The export has no network, upload or shared-cache writes. Each new job gets a new output path. The cluster launcher uses the same R, package path and project allocation as the earlier ITGAD extraction.

## Output tables

- points.csv gives gene, tissue, cs, lead_snp, genotype and expression. There is one point per donor per Slider lead. Original normalization, sex adjustment, minor-allele orientation, SNP filtering and the genotype-count rule follow the deployed scan. With multiple leads, the R routine subtracts the other leads' posterior fitted effects using the joint beta and delta moment. No additive reference line or simulated data enter the expression values.
- boxes.csv uses the original R boxplot statistics and all group means and counts, ready to overlay with points.csv. An R plotter can reconstruct these summaries directly from the points.
- regional.csv gives all marginal SNP PIPs for each additive and npmle fit. All regional SNPs are retained even in fits without a credible set. Coordinates refer to GRCh38.
- members.csv lists every set and member with a lead flag, set size and purity. Overlapping sets have separate membership rows. Use purity above 0.50 for retained sets. A low-purity reported set is distinct from a fit with no reported set.
- r2.csv gives squared Pearson correlations between every pair of distinct reported leads from the two methods in the same tissue. The calculation uses the genotype matrix before any expression adjustment.
- audit.csv and inputs.csv record sample counts, data checks, convergence and source fingerprints. The original Slider sample IDs are checked directly. Additive fits lacking sample IDs are checked by sample count and variant identity. Identifiers and fit objects are excluded from the export.

The job expects 15 gene–tissue pairs, 24 Slider credible sets, 7,795 expression values across 72 genotype groups and 72,830 marginal SNP PIPs across both methods. It checks leads, memberships, PIPs, purities and Slider effects against the original numerical exports. The original R panel selection omitted the RGS11 adipose singleton, so its aggregate check comes from the numerical multi-tissue member summary.

## Rebuild from the susie_mix repository

Run the following from the root with an unused release suffix.

    python -B script/analysis/case_studies/case_inputs_04/build.py case_inputs_65958480_05

The builder writes identical ZIPs to the release directory and the project root. An existing top-level copy must match exactly. The generated case_inputs_04.zip includes its R source, Slurm launcher, checks and versioned helper extracts, all covered by SHA-256. To smoke-test a fresh extraction independently, run the following from the directory containing case_inputs_04.

    Rscript --vanilla case_inputs_04/test.R

The smoke tests exercise the archive and synthetic data only. The actual original-data extraction requires the frozen RCC scan and the original genotype input.

