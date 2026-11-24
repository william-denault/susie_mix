Slurm launch-path hotfix -- 2026-11-19

The previous job.sh derived its runtime path from BASH_SOURCE[0]. Slurm
copies the batch script to its spool directory, so this pointed to a
nonexistent runtime.py. This fix derives the path from the absolute run
directory passed as the first job argument. It works from a copied script.

Upload this small ZIP, then on Midway3:
  cd /home/wdenault
  unzip -o slider_l1_launch_fix_midway3_rcc_2026-11-19.zip
  cd slider_l1_launch_fix_midway3_2026-11-19
  bash start.sh
  bash status.sh

Only the installed job.sh, its two checksum manifests, and the installed
code receipt are updated. Original versions are backed up. Fits, tissue
checkpoints, source caches, model settings, package sources, job history
and retry counters are unchanged. No jobs are cancelled or requeued.
The scan must be idle for first application. Repeated calls are idempotent.
An interrupted patch is recoverable by rerunning this bundle's start.sh.

The installed resume command is invoked after the patch. It retries the
environment check, then automatically starts the gene controller. A short
accounting delay can require rerunning resume.sh after the old job is
confirmed terminal. The environment and gene settings remain unchanged:
pi-dfreedman/caslake, 24G workers and 48G retries, actual SuSiE slider L=1.

Use THIS hotfix folder's status.sh and resume.sh after patching, or call
the installed scripts directly in:
  /project2/mstephens/wdenault/susie_mix/experiments/slider_l1_initialization/run_2026-11-19/repairs/l1_susie_resume_2026-11-19
The old uploaded resume bundle is retained unchanged; its start/resume
commands intentionally reject a different installed checksum manifest.

The cluster error log can confirm the original failing path:
  logs/full_environment_resume_001_63490844_*.err
Source: https://slurm.schedmd.com/sbatch.html (batch script transfer).
