#!/bin/bash
# LOGIN NODE, after fetch_hks.sh. Submits the HKS build, then the experiment once the build succeeds.
set -euo pipefail
cd "$(dirname "$0")/.."; export HKSB_REPO=$PWD; source scripts/env.sh
[ -f "$HKS_DIR/fetch.ok" ] || die "run scripts/fetch_hks.sh first"
mkdir -p "$HKSB_RUNS/logs"
B=$(sbatch --parsable -J hksb-hksbuild -o "$HKSB_RUNS/logs/build_hks.out" scripts/build_hks.sh); echo "build     $B"
F=$(sbatch --parsable -J hksb-fallback -o "$HKSB_RUNS/logs/fallback.out" --dependency=afterok:$B -t 24:00:00 scripts/fallback.sh); echo "fallback  $F"
echo SUBMITTED
