#!/bin/bash
# LOGIN NODE, after fetch_labelsets.sh. Submits the comparison of HKS and Kraken2 with long k-mers.
set -euo pipefail
cd "$(dirname "$0")/.."; export HKSB_REPO=$PWD; source scripts/env.sh
for f in "$HKSB_RUNS/fallback/bed/k63.smooth.bed" "$HKSB_RUNS/fallback/bed/k47.smooth.bed" "$HKSB_DATA/hg002v1.1.fasta" "$ANNOT/hg002v1.1.cenSatv2.0.noheader.bed" "$KRAKEN_BIN/kraken2" "$HKS" "$LADDER"; do [ -s "$f" ] || die "missing $f"; done
mkdir -p "$HKSB_RUNS/logs"
W=(--constraint=${HKSB_NODES:-c} --exclude=${HKSB_EXCLUDE:-ukko3-802,ukko3-804,ukko2-pekka,ukko2-paavo})
K=$(sbatch --parsable "${W[@]}" -J hksb-kraken63 -o "$HKSB_RUNS/logs/kraken63.out" -t "${HKSB_TIME:-3:00:00}" scripts/kraken63.sh); echo "kraken63  $K"
echo SUBMITTED
