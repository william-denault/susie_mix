# Supplementary Figure S40 with the NPMLE prior

The [published S40](../../output/figure_manuscript/figures/lead_direction.pdf) uses RCC job 66106005.
The combined local archive was `s40_and_cases.tar.gz`. Its NPMLE RDS and original
counts are under `output/figure_manuscript/s40_npmle/`. No further RCC job is needed for these data.

```bash
Rscript --vanilla script/figure_manuscript/08_s40_npmle.R output/figure_manuscript/s40_npmle/slider_lead_effects_npmle.rds output/figure_manuscript/s40_66106005_02
Rscript --vanilla script/figure_manuscript/08_s40_checks.R s40_66106005_02
```

Use fresh names for new runs. The published run used suffix `_01`. The [checks](../../summary/analysis/s40_66106005_01/s40_checks.csv)
count each gene, allele-coded lead and tissue once. All 680 qualifying observations at 180 recurrent pairs
had matching signs of β and δ. This agreement within a tissue is distinct from agreement of the sign of δ
across tissues. The four highlighted tissues had 52 of 154 matching signs, rising to 36 of 51
with at least 10 donors per genotype. These are restrictions of existing fits.

## Fresh export from saved fits

Upload `s40_npmle.zip` to the RCC project root. Submit one read-only pass over
the saved NPMLE fits from that directory.

```bash
cd /project2/mstephens/wdenault/susie_mix
unzip -n s40_npmle.zip
sha256sum --quiet -c s40_npmle/SHA256SUMS && sbatch s40_npmle/run.sh
```

Use `tail -n 12 s40_npmle/s40_*.log` to see progress. Once a job has
stopped, the same sbatch command resumes completed batches of 50 genes.
No analysis is refitted. The first run can be I/O intensive.
The output at `output/figure_manuscript/s40_npmle/` contains the PDF,
sign counts, provenance, manuscript counts and a small per-lead RDS.
Transfer just `s40_results.tar.gz` from that directory back to the
local project. Keep fit objects and individual-level data on RCC.

To check a submission from the project root, set `jid` to its actual job ID.
The Slurm state `R` means it is still running. The archive is written only
after both R steps finish. The directory is nested under `figure_manuscript`.

```bash
jid=66106005
out=output/figure_manuscript/s40_npmle
sacct -X -j "$jid" --format=JobID,State,ExitCode,Elapsed
tail -n 15 "s40_npmle/s40_${jid}.log"
ls -lh "$out"
if [ -f "$out/s40_results.tar.gz" ]; then tar -tzf "$out/s40_results.tar.gz"; fi
```

The figure uses both conditional posterior means at the same lead SNP in
the same fitted effect. Each high-purity CS contributes one lead unless
its slider is fixed at zero. The figure includes all 27 tissues and
applies no PIP threshold. Colour separates calls at SNP-level slider
lfsr below 0.05 from the remaining points. Triangles mark every lead
from ovary, prostate, uterus or vagina. Testis is in the remaining 23.
Panel b uses leads for which both posterior means have a sign.
The NPMLE scan has 31,895 high-purity CSs and 1,727 lead calls,
including 154 calls in the four highlighted tissues. The CS-level
threshold selects 1,612 sets and is a separate comparison.

For a local redraw from the synced RDS use the standalone script
`08_s40_npmle.R`. It accepts a path to the RDS and a new output directory.
The code bundle contains no GTEx data. Keep the returned research outputs local.
