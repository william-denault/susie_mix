#!/bin/bash
set -euo pipefail
cd "$(dirname "$0")"
sha256sum -c SHA256SUMS
python3 repair.py
exec bash /home/wdenault/slider_prior_informed_em_2026-11-16/start.sh --resume
