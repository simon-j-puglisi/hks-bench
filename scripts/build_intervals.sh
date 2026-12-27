#!/bin/bash -l
#SBATCH -c 8
#SBATCH --mem=24G
#SBATCH -t 0:40:00
# Compiles a patched copy of HKS and the interval tools, then checks them against brute force. The unpatched HKS is not touched.
set -euo pipefail
HKSB_REPO=${HKSB_REPO:-${SLURM_SUBMIT_DIR:-$PWD}}; [ -f "$HKSB_REPO/scripts/env.sh" ] || { echo "submit from the hks-bench checkout"; exit 1; }
source "$HKSB_REPO/scripts/env.sh"
header build_intervals
[ -f "$HKS_DIR/fetch.ok" ] || die "run scripts/fetch_hks.sh on the login node first"
if [ ! -d "$HKSI_DIR" ]; then
  P=$(mktemp -d "$HKSB_TOOLS/hksi.part.XXXX")
  tar -C "$HKS_DIR" --exclude=./target --exclude='./ladder-*' --exclude='./readrule-*' -cf - . | tar -C "$P" -xf -
  (cd "$P" && git apply "$HKSB_REPO/patches/hks-interval-labels.patch" && grep -q 'if !dummy_marks\[colex\]' src/build.rs) || die "patch failed in $P"
  chmod 755 "$P"; mv -T "$P" "$HKSI_DIR"
fi
cd "$HKSI_DIR"
cargo build --release --offline > build.log 2>&1 || { tail -30 build.log; die "cargo build failed"; }
rustc -O --edition 2021 -o "$PIECES.part" "$HKSB_REPO/src/pieces.rs"; mv "$PIECES.part" "$PIECES"
rustc -O --edition 2021 -o "$SCORE.part" "$HKSB_REPO/src/score_regions.rs"; mv "$SCORE.part" "$SCORE"
python3 "$HKSB_REPO/tests/check_intervals.py" "$HKSI" "$PIECES" "$SCORE"
echo INTERVALS_BUILD_DONE
