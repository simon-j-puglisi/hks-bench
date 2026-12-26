#!/bin/bash
# Tests the microbial job on a fake HumGut in a new temporary directory.
# usage: tests/run_micro.sh HKS_BINARY KRAKEN_DIR
set -euo pipefail
R=$(cd "$(dirname "$0")/.." && pwd); W=$(mktemp -d); echo "test directory $W"; python3 "$R/tests/test_micro.py" "$W"
export SLURM_CPUS_PER_TASK=2 HKSB_REPO=$R HKSB_RUNS=$W/runs HKSB_TOOLS=$W/tools HKSB_HUMGUT_TSV=$W/HumGut2.tsv HKSB_HUMGUT_FNA=$W/fna HKSB_KRAKEN_BIN=$2
B=$W/tools/hks-04bbc52/target/release; mkdir -p "$B"; cp "$1" "$B/hks"
bash "$R/scripts/micro.sh" pilot 60 3 1500 > "$W/log" 2>&1 || { tail -30 "$W/log"; exit 1; }
tail -1 "$W/log"; python3 "$R/tests/check_rule.py" "$W/runs/micro/pilot"
bash "$R/scripts/micro.sh" pilot 60 3 1500 | tail -1
