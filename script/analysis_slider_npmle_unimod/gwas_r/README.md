# Recover a Midway3 GWAS run that stopped while loading susieR

This add-on is for the follow-up bundle installed in `susie_mix`. The error from `gp_design` means that R could not load the package or one of its dependencies. Job 65386425 stopped before saving a new GWAS plan. Its dependent jobs required a successful preparation. The status scripts also display recorded IDs after the jobs leave the queue.

## Run from the login node

Skip submission if a replacement run is already under way. Copy `slider_gwas_r_midway3.zip` to your RCC home directory. Keep the existing GWAS and follow-up bundle in place.

```bash
cd /project2/mstephens/wdenault/susie_mix
unzip -n "$HOME/slider_gwas_r_midway3.zip"
bash job/slider_gwas_r.sh submit both
bash job/slider_gwas_r.sh status
```

The first job runs on caslake. It tries your exported `GWAS_R_LIBRARY`, a previously validated path, the Smooth scan's saved libraries and the project's other candidate paths. Each attempt uses a fresh R session under `R/4.2.0` and `gsl`. The log prints the actual namespace error and paths. An early failed probe is expected if a later one works. The job checks `data.table`, both required `susieR` functions and the existing synthetic GWAS fine-mapping test. On success it prints `Validated GWAS_R_LIBRARY=` followed by the selected library path. It then calls the original `bash job/slider_gwas.sh submit both` once, with that library exported for GWAS and Python 3.11.9 loaded if `GWAS_PYTHON` is unset. The original launcher prints the new job IDs in the setup log.

If the start job cannot find a working library and there is no frozen GWAS plan, it builds a private library using the bundled, checksum-verified sources including `susieR` 0.16.6. The build relies on the Midway3 compiler and modules for the remaining dependencies, including Rcpp, Rfast, mixsqp, ggplot2, crayon, reshape and Matrix. It requires no external downloads. A failed installation or synthetic fit stops the workflow. An existing plan requires the original package versions. The script never deletes a plan, installs into a scan library or changes `FU_R_LIBRARY`.

## Monitoring

```bash
bash job/slider_gwas_r.sh status
bash job/slider_gwas.sh status
bash job/slider_followup.sh status both
```

The setup log, validated library pointer and any private builds are under `${FU_INPUT:-data/slider_enrichment_coloc}/environment/gwas_R42/`. The original GWAS and follow-up logs remain in their usual locations. If the setup log ends with a Slurm submission error **after** validation, check the queue and partial submissions first. If there are no active jobs, the same library can be used from the login shell.

```bash
module load python/3.11.9
export GWAS_PYTHON="$(python3 -c 'import sys; print(sys.executable)')"
export GWAS_R_LIBRARY="$(cat "${FU_INPUT:-data/slider_enrichment_coloc}/environment/gwas_R42/library.path")"
bash job/slider_gwas.sh submit both
```

## Optional diagnostics

* `bash job/slider_gwas_r.sh check` only checks namespaces and package versions on the current node. It neither builds packages nor submits jobs.
* `bash job/slider_gwas_r.sh setup` queues a compute-node check and private build if required. It stops after writing the validated library path.
* `bash job/slider_gwas_r.sh submit gwas` and `submit coloc` pass those modes through to the original launcher.
* Rebuild the add-on from the local source tree with `python script/analysis_slider_npmle_unimod/gwas_r/build.py`. The ZIP adds a separate job, diagnostics and package sources. It preserves both existing checksum manifests.
