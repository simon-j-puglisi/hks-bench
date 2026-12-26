#!/bin/bash
# LOGIN NODE, after fetch_cliffy.sh. Submits the build, then acro, then all, each once the one before succeeds.
set -euo pipefail
cd "$(dirname "$0")/.."; export HKSB_REPO=$PWD; source scripts/env.sh
[ -f "$HKSB_TOOLS/fetch.ok" ] || die "run scripts/fetch_cliffy.sh first"
mkdir -p "$HKSB_RUNS/logs"
B=$(sbatch --parsable -J hksb-build -o "$HKSB_RUNS/logs/build.out" scripts/build_cliffy.sh); echo "build  $B"
A=$(sbatch --parsable -J hksb-rep-acro -o "$HKSB_RUNS/logs/repstats_acro.out" --dependency=afterok:$B --mem=${HKSB_MEM_ACRO:-80G} -t 6:00:00 scripts/repstats.sh acro); echo "acro   $A"
W=$(sbatch --parsable -J hksb-rep-all -o "$HKSB_RUNS/logs/repstats_all.out" --dependency=afterok:$A --mem=${HKSB_MEM_ALL:-300G} -t 24:00:00 scripts/repstats.sh all); echo "all    $W"
echo SUBMITTED
