#!/bin/bash
set -euo pipefail
bundle=$(cd "$(dirname "$0")" && pwd -P)
cd "$bundle"
sha256sum -c SHA256SUMS
nohup python3 -u "$bundle/recover.py" wait >> "$bundle/launcher.log" 2>&1 < /dev/null &
echo "Started waiting launcher PID $!. This is not a Slurm job ID."
echo "Log: $bundle/launcher.log"
echo 'No repair job enters Slurm until planning job 50152381 has completed successfully.'
