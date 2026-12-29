# ITGAD across 27 GTEx tissues

This optional RCC job reads the original SuSiE 1.0 and fixed-prior Slider fits. It makes no new fits. From the original project root on RCC after uploading itg_export.zip, run

    unzip -n itg_export.zip
    sha256sum --quiet -c itg_export/SHA256SUMS && sbatch itg_export/run.sh

Return only the new summary/analysis/itg_export_JOBID/ directory with COMPLETE. Keep the scheduler log on RCC. The job uses the scan's original PLINK and data.table environment. PLINK scratch files stay in the job's temporary directory and the deployed extraction routine removes them.

Read alleles.csv first. The saved key chr16_31393250_T_C_b38_T preserves PLINK's original T dosage label. The job records the global flip decision from the original QC routine, checks it against every extracted dosage and reports the allele actually counted by Slider. In tissues.csv the groups 0, 1 and 2 count copies of that allele. A global flip reverses the homozygote order for an analysis oriented to T. The heterozygote midpoint contrast is invariant to reversal.

For each tissue, the job checks the reconstructed sample order, SNP order, genotype counts and marginal association diagnostic against both saved Slider fits. It checks additive sample counts and SNP identities. The original additive sample IDs are unavailable. The shared_with_liver column counts overlapping Slider donors. Expression means use the sex-adjusted, twice rank-normalized scan response without removing other signals. Groups with fewer than five donors have blank means. The midpoint gap equals mean1 minus the average of mean0 and mean2.

Each model reports the saved marginal SNP PIP, total reported CS count, number of CSs containing this SNP and number containing it at purity above 0.50. A tested SNP can have a PIP without a CS. A filtered SNP has a blank PIP. No component-specific delta is extrapolated beyond reported sets. The job compares these counts and available lead PIPs to checks.csv from the two agreement exports. inputs.csv records source checksums.

To rebuild and test locally from the original repository root, select an unused suffix and run

    python -B script/analysis/case_studies/itg_export/build.py itg_export_65958480_02
    Rscript --vanilla script/analysis/case_studies/itg_export/test.R summary/analysis/itg_export_65958480_02/itg_export.zip

The test uses mock donors, the deployed QC and phenotype routines, the archived comparison checks and the packaged code. Only the RCC job can establish the actual allele and off-CS PIPs.
