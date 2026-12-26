#!/bin/bash
# Runs the whole chain on tiny fake chromosomes in a new temporary directory,
# with stand-ins for Slurm and modules. Needs gcc-14, g++-14 and network access.
set -euo pipefail
R=$(cd "$(dirname "$0")/.." && pwd); T=$(mktemp -d); echo "test directory $T"
mkdir -p "$T/bin" "$T/split" "$T/home/proj/hks-bench-data"
cat > "$T/bin/sbatch" <<'S'
#!/bin/bash
echo "sbatch $*" >> "$STUB/calls"; o=
while [ $# -gt 0 ]; do case "$1" in -o) o=$2; shift 2;; -J|-t) shift 2;; --*) shift;; *) break;; esac; done
cp "$1" "$STUB/spooled.sh"; shift
SLURM_SUBMIT_DIR=$PWD bash "$STUB/spooled.sh" "$@" > "$o" 2>&1 || { echo "job failed: $o" >&2; tail -20 "$o" >&2; exit 1; }
echo $((RANDOM+1000))
S
chmod +x "$T/bin/sbatch"; ln -s "$(command -v g++-14)" "$T/bin/g++"; ln -s "$(command -v gcc-14)" "$T/bin/gcc"
module() { echo "module $*" >&2; }; export -f module
python3 - "$T" <<'P'
import gzip, random, sys
random.seed(2); d = sys.argv[1]; g = ''.join(random.choice('ACGTacgt') for _ in range(60000))
with gzip.open(d + '/home/proj/hks-bench-data/chm13v2.0.fa.gz', 'wt') as f:
    for i in range(25):
        a = random.randrange(40000); s = g[a:a + 9000 + 100 * i]
        t = '>c%d\n' % i + '\n'.join(s[j:j+60] for j in range(0, len(s), 60)) + '\n'
        f.write(t); open('%s/split/%d.fna' % (d, i), 'w').write(t)
P
(cd "$T/split" && sha1sum *.fna) > "$T/sums"
export HOME=$T/home PATH=$T/bin:$PATH STUB=$T HKSB_SUMS=$T/sums; : > "$T/calls"
cd "$R"; bash scripts/fetch_cliffy.sh; bash scripts/submit_repstats.sh
cat "$T/calls"; for f in build repstats_acro repstats_all; do echo "--- $f"; cat "$HOME/proj/hks-bench-runs/logs/$f.out"; done
echo "--- left on disk"; ls "$HOME/proj/hks-bench-runs/repstats/all" "$HOME/proj/hks-bench-data"
