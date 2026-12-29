#!/bin/bash
# Run with bash from the Midway project root. Preserve the archived kit verbatim.
set -euo pipefail
sha256sum --quiet -c case_inputs_04/SHA256SUMS
grep -qx 'export SCAN_JOB_MEMORY_MIB=32768 SCAN_PLINK_MEMORY_MIB=18432' case_inputs_04/run.sh || {
  echo 'Unexpected case_inputs_04 launcher. Check the extracted archive.' >&2
  exit 1
}
# sbatch takes the script on stdin. The command-line request overrides #SBATCH --mem.
sed 's/SCAN_JOB_MEMORY_MIB=32768/SCAN_JOB_MEMORY_MIB=24576/' case_inputs_04/run.sh |
  sbatch --parsable --mem=24G

