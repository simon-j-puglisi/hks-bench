#!/bin/bash -l
# LOGIN NODE. Downloads HKS at a fixed commit with its libraries. Compiles nothing. Deletes nothing.
set -euo pipefail
HKSB_REPO=$(cd "$(dirname "$0")/.." && pwd); source "$HKSB_REPO/scripts/env.sh"
header fetch_hks
if [ -f "$HKS_DIR/fetch.ok" ]; then echo "already fetched"; echo HKS_FETCH_DONE; exit 0; fi
[ ! -e "$HKS_DIR" ] || die "$HKS_DIR exists from an unfinished fetch; move it aside and rerun"
command -v cargo >/dev/null || die "cargo not found"
mkdir -p "$HKSB_TOOLS"
git clone -q https://github.com/jnalanko/HKS "$HKS_DIR"; cd "$HKS_DIR"
git checkout -q "$HKS_COMMIT"; git submodule update -q --init --recursive
cargo fetch -q
touch fetch.ok
git log -1 --format='HKS %h %s'; echo HKS_FETCH_DONE
