# Midway3 recovery for the MPRA certificate failure

GWAS preparation reached the end of the R step and wrote the run plan, then Python could not verify the certificate while fetching the original MPRA files. The starter analysis can keep that plan. This add-on uses the installed follow-up and R recovery bundles, including the validated R library pointer. It adds three byte-for-byte Wang et al. source files and their download record under `data/slider_enrichment_coloc/raw/annotations/mpra`. No other package, variant, model or annotation settings change.

## Resume the combined run

Copy `slider_gwas_https_midway3.zip` to the Midway3 home directory and run once from the same project. The instructions assume the default starter root, traits and chromosomes.

```bash
cd /project2/mstephens/wdenault/susie_mix
unzip -n "$HOME/slider_gwas_https_midway3.zip" &&
bash job/slider_gwas_https.sh submit
```

To see the current log and Slurm accounting, run the following command whenever needed. It returns to the shell immediately.

```bash
bash job/slider_gwas_https.sh status
```

The first job validates the package versions against the saved plan and runs the original MPRA preparation with `--offline`. It verifies the raw files, cell-line counts and reported tiers. Measured variants with compatible GRCh38 alleles total 10,215 in K562 and 10,088 in HepG2. The subsequent GWAS job will reuse these originals with MPRA enabled.

Before submitting the nine analysis jobs, the compute node checks each unstaged starter GWAS gzip header, both small LD metadata files against their pinned hashes, and one missing LD archive header. This samples connectivity. The original downloaders still check full files. If a certificate fails, the check tries Python defaults, system CA files and the local certifi package when available. It keeps verification enabled, exports a successful setting to the original launcher and leaves the user's shell unchanged. See the [Python SSL trust settings](https://docs.python.org/3.11/library/ssl.html#ssl.get_default_verify_paths). No certificates are added to the system or shipped in the ZIP.

The log and Slurm IDs for this attempt are in `data/slider_enrichment_coloc/runs/starter_v1/https`. The status command queries those IDs even on later days. Job completion requires the final `sldfu_both_verify` job to succeed.

## If compute nodes cannot reach the public sources

The check stops before submitting the nine jobs. On a network-enabled node permitted for data transfers with this project mounted, use the same project directory. The first command tests connectivity only and prepares the small local MPRA tracks. The second runs the original download command in the foreground, roughly 6 GB for the default inputs.

```bash
bash job/slider_gwas_https.sh check &&
bash job/slider_gwas_https.sh download
```

After the download finishes, run `bash job/slider_gwas_https.sh submit` once from Midway3. The check skips fully staged sources and the original workers validate their contents. If a trusted site CA file is needed, use the one supplied by RCC in `SSL_CERT_FILE`. Avoid disabling certificate verification.
