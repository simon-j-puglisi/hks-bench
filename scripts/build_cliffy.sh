#!/bin/bash -l
#SBATCH -C c8
#SBATCH -c 8
#SBATCH --mem=24G
#SBATCH -t 1:00:00
# Compiles Cliffy (-march=native, so c8 nodes only) and checks it on a small random text.
set -euo pipefail
HKSB_REPO=${HKSB_REPO:-${SLURM_SUBMIT_DIR:-$PWD}}; [ -f "$HKSB_REPO/scripts/env.sh" ] || { echo "submit from the hks-bench checkout"; exit 1; }
source "$HKSB_REPO/scripts/env.sh"
header build_cliffy
[ -f "$HKSB_TOOLS/fetch.ok" ] || die "run scripts/fetch_cliffy.sh on the login node first"
load_gcc
if [ ! -f "$HKSB_TOOLS/build.ok" ]; then
  make -C "$CLIFFY_BUILD" install -j8 > "$HKSB_TOOLS/make.log" 2>&1 || { tail -30 "$HKSB_TOOLS/make.log"; die "make failed"; }
fi
T=$(mktemp -d "$HKSB_TOOLS/smoke.XXXX")
python3 - "$T" <<'P'
import random, sys
random.seed(1); d = sys.argv[1]
s = ''.join(random.choice('ACGTacgt') for _ in range(30000))
for i in (1, 2):
    open('%s/%d.fna' % (d, i), 'w').write('>s\n%s\n' % s[:10000 * (i + 1)])
open(d + '/list', 'w').write('%s/1.fna 1\n%s/2.fna 2\n' % (d, d))
P
export PFPDOC_BUILD_DIR=$CLIFFY_BUILD
"$CLIFFY_BUILD/cliffy" repstats -f "$T/list" -o "$T/x" -r > "$T/log" 2>&1 || { cat "$T/log"; die "smoke test crashed"; }
grep -q 'n = 100001,' "$T/log" || { cat "$T/log"; die "smoke test: expected n = 100001"; }
touch "$HKSB_TOOLS/build.ok"
echo "smoke test passed"; echo BUILD_DONE
