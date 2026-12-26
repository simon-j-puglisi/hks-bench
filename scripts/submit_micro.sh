#!/bin/bash
# LOGIN NODE. usage: scripts/submit_micro.sh pilot|full . HKS must be built. Nothing here is timed for the paper.
set -euo pipefail
cd "$(dirname "$0")/.."; export HKSB_REPO=$PWD; source scripts/env.sh
[ -x "$HKS" ] || die "HKS is not built yet"
case "${1:?pilot or full}" in
  pilot) A=(pilot 1000 5 100000); R=(-t 4:00:00) ;;
  full) A=(full 1000000 20 300000); R=(-t 24:00:00 --mem=256G -c 32) ;;
  *) die "pilot or full" ;;
esac
mkdir -p "$HKSB_RUNS/logs"
J=$(sbatch --parsable --constraint=${HKSB_NODES:-c} --exclude=${HKSB_EXCLUDE:-ukko3-802,ukko3-804,ukko2-pekka,ukko2-paavo} -J "hksb-micro-$1" -o "$HKSB_RUNS/logs/micro_$1.out" "${R[@]}" scripts/micro.sh "${A[@]}")
echo "micro $1  $J"; echo SUBMITTED
