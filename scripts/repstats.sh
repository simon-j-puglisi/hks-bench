#!/bin/bash -l
#SBATCH -C c8
#SBATCH -c 1
# usage: sbatch ... scripts/repstats.sh acro|all
# Splits CHM13 if needed, then counts BWT runs of the chosen chromosomes on both strands.
set -euo pipefail
SET=${1:?acro or all}
HKSB_REPO=${HKSB_REPO:-${SLURM_SUBMIT_DIR:-$PWD}}; [ -f "$HKSB_REPO/scripts/env.sh" ] || { echo "submit from the hks-bench checkout"; exit 1; }
source "$HKSB_REPO/scripts/env.sh"
header repstats "$SET"
ORDER=$HKSB_REPO/data/order_$SET.tsv; [ -f "$ORDER" ] || die "unknown set $SET"
[ -f "$HKSB_TOOLS/build.ok" ] || die "Cliffy is not built"
load_gcc
D=$HKSB_RUNS/repstats/$SET; mkdir -p "$D"
if [ -f "$D/result.txt" ]; then cat "$D/result.txt"; echo REPSTATS_DONE; exit 0; fi
C=$HKSB_DATA/chromosomes
if [ ! -d "$C" ]; then
  P=$(mktemp -d "$HKSB_DATA/chromosomes.part.XXXX")
  zcat "$HKSB_DATA/chm13v2.0.fa.gz" | awk -v d="$P" 'BEGIN{n=0} /^>/{if(o)close(o); o=d "/" n++ ".fna"} {print > o}'
  (cd "$P" && sha1sum -c --quiet "$HKSB_SUMS") || die "chromosome checksums differ, see $P"
  chmod 755 "$P"; mv -T "$P" "$C"
fi
i=0; : > "$D/list"
while IFS=$'\t' read -r name file; do
  i=$((i+1)); [ -s "$C/$file" ] || die "missing $C/$file"; echo "$C/$file $i" >> "$D/list"
done < "$ORDER"
BASES=$(cut -d' ' -f1 "$D/list" | xargs cat | grep -v '^>' | tr -d '\n' | wc -c)
echo "documents $i | bases $BASES | expected n $((2*BASES+1))"
export PFPDOC_BUILD_DIR=$CLIFFY_BUILD
python3 "$HKSB_REPO/scripts/timeit.py" "$D/time.tsv" "repstats_$SET" "$CLIFFY_BUILD/cliffy" repstats -f "$D/list" -o "$D/x" -r > "$D/cliffy.log" 2>&1 \
  || { tail -20 "$D/cliffy.log"; ls -l "$D"; die "repstats failed"; }
echo "disk used: $(du -sh "$D" | cut -f1)"
python3 - "$D" "$BASES" "$SET" <<'P' > "$D/result.part" || { cat "$D/result.part"; tail -5 "$D/cliffy.log"; die "result check failed"; }
import re, sys
d, bases, name = sys.argv[1], int(sys.argv[2]), sys.argv[3]
m = re.search(r'n = (\d+), r = (\d+)', open(d + '/cliffy.log').read())
if not m: sys.exit('no n and r in the log')
n, r = int(m[1]), int(m[2])
if n != 2 * bases + 1:
    print('n = %d but expected %d' % (n, 2 * bases + 1)); sys.exit(1)
print('set %s\tn %d\tr %d\tr/n %.4f' % (name, n, r, r / n))
print('projected Cliffy query memory at 188 bytes per run (25 categories): %.0f GiB' % (r * 188 / 2**30))
P
mv "$D/result.part" "$D/result.txt"
# Only this job's own intermediates: files named x.fna* inside this run's directory.
rm -f -- "${D:?}"/x.fna*
cat "$D/result.txt"; tail -1 "$D/time.tsv"
echo REPSTATS_DONE
