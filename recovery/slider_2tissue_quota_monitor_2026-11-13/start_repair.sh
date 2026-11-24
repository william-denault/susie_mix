#!/bin/bash
set -euo pipefail
cd "$(dirname "$0")"
sha256sum -c SHA256SUMS
python3 -u quota_report.py start
exec python3 -u recover.py retry
