#!/bin/bash -l
#SBATCH -C c8
#SBATCH -c 8
#SBATCH --mem=24G
#SBATCH -t 1:00:00
# Compiles HKS and the ladder evaluator, then checks both against brute force on small random genomes.
set -euo pipefail
HKSB_REPO=${HKSB_REPO:-${SLURM_SUBMIT_DIR:-$PWD}}; [ -f "$HKSB_REPO/scripts/env.sh" ] || { echo "submit from the hks-bench checkout"; exit 1; }
source "$HKSB_REPO/scripts/env.sh"
header build_hks
[ -f "$HKS_DIR/fetch.ok" ] || die "run scripts/fetch_hks.sh on the login node first"
cd "$HKS_DIR"
cargo build --release --offline > build.log 2>&1 || { tail -30 build.log; die "cargo build failed"; }
rustc -O --edition 2021 -o "$LADDER.part" "$HKSB_REPO/src/ladder.rs"; mv "$LADDER.part" "$LADDER"
"$HKS" lookup --help 2>&1 | grep -m1 -o "hks version.*" || true
python3 "$HKSB_REPO/tests/check_ladder.py" "$HKS" "$LADDER"
echo HKS_BUILD_DONE
