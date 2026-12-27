#!/bin/bash
# LOGIN NODE, after fetch_labelsets.sh. Submits the build and check, then the experiment once that succeeds.
set -euo pipefail
cd "$(dirname "$0")/.."; export HKSB_REPO=$PWD; source scripts/env.sh
for f in "$HKSB_RUNS/fallback/chm13.hksb" "$HKSB_RUNS/fallback/contigs" "$HKSB_DATA/hg002v1.1.fasta" "$ANNOT/hg002v1.1.paternal.bb" "$ANNOT/hg002v1.1.cenSatv2.0.noheader.bed" "$HKS_DIR/fetch.ok"; do [ -s "$f" ] || [ "$f" = "$HKS_DIR/fetch.ok" -a -e "$f" ] || die "missing $f"; done
mkdir -p "$HKSB_RUNS/logs"
W=(--constraint=${HKSB_NODES:-c} --exclude=${HKSB_EXCLUDE:-ukko3-802,ukko3-804,ukko2-pekka,ukko2-paavo})
B=$(sbatch --parsable "${W[@]}" -J hksb-ivbuild -o "$HKSB_RUNS/logs/build_intervals.out" scripts/build_intervals.sh); echo "build      $B"
L=$(sbatch --parsable "${W[@]}" -J hksb-labels -o "$HKSB_RUNS/logs/labelsets.out" --dependency=afterok:$B -t "${HKSB_TIME:-4:00:00}" scripts/labelsets.sh); echo "labelsets  $L"
echo SUBMITTED
