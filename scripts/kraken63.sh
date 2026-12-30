#!/bin/bash -l
#SBATCH -c 32
#SBATCH --mem=96G
# Kraken2 with long k-mers against HKS on HG002, before and after the same smoothing, by region.
# Uses the HKS labels and the unpacked HG002 from the fallback run, and only reads them. Finished stages are skipped.
set -euo pipefail
HKSB_REPO=${HKSB_REPO:-${SLURM_SUBMIT_DIR:-$PWD}}; [ -f "$HKSB_REPO/scripts/env.sh" ] || { echo "submit from the hks-bench checkout"; exit 1; }
source "$HKSB_REPO/scripts/env.sh"
header kraken63
T=${SLURM_CPUS_PER_TASK:-4}; FB=$HKSB_RUNS/fallback; QN=$FB/contigs; Q=$HKSB_DATA/hg002v1.1.fasta; H=$HKSB_REPO/data/chromosome_tree.txt
CEN=$ANNOT/hg002v1.1.cenSatv2.0.noheader.bed
for f in "$HKS" "$LADDER" "$QN" "$Q" "$CEN" "$CHROMS/0.fna" "$KRAKEN_BIN/kraken2"; do [ -s "$f" ] || die "missing $f"; done
for k in 63 47; do for x in "" .smooth; do [ -s "$FB/bed/k$k$x.bed" ] || die "missing $FB/bed/k$k$x.bed"; done; done
D=$HKSB_RUNS/kraken63; mkdir -p "$D/bed" "$D/res" "$KTOOLS"; cd "$D"
tm() { python3 "$HKSB_REPO/scripts/timeit.py" "$D/time.tsv" "$@"; }
for x in kraken_bed compare_tools; do [ -x "$KTOOLS/$x" ] || { rustc -O --edition 2021 -o "$KTOOLS/$x.part" "$HKSB_REPO/src/$x.rs"; mv "$KTOOLS/$x.part" "$KTOOLS/$x"; }; done
PATH=$KRAKEN_BIN:$PATH; kraken2 --version | head -1
if [ ! -f library/ok ]; then
  mkdir -p library taxonomy
  python3 - "$H" "$HKSB_REPO/data/order_all.tsv" "$CHROMS" <<'P'
import sys
tree = [l.split() for l in open(sys.argv[1]) if l.strip()]; par = dict(tree)
order = ['root']
for x in order: order += [c for c, p in tree if p == x]     # parents first
tid = {n: i + 1 for i, n in enumerate(order)}
assert len(tid) == len(par) + 1
open('taxids.tsv', 'w').write(''.join('%d\t%s\n' % (i, n) for n, i in tid.items()))
open('taxonomy/names.dmp', 'w').write(''.join('%d\t|\t%s\t|\t\t|\tscientific name\t|\n' % (i, n) for n, i in tid.items()))
open('taxonomy/nodes.dmp', 'w').write(''.join('%d\t|\t%d\t|\tno rank\t|\n' % (i, tid[par.get(n, n)]) for n, i in tid.items()))
with open('files', 'w') as fs:
    for l in open(sys.argv[2]):
        name, f = l.split()
        with open(sys.argv[3] + '/' + f) as i, open('library/%s.fna' % name, 'w') as o:
            head = next(i); assert head[0] == '>'
            o.write('>%s|kraken:taxid|%d\n' % (name, tid[name]))
            for x in iter(lambda: i.read(1 << 24), ''):
                assert '>' not in x; o.write(x)
        fs.write('library/%s.fna\n' % name)
P
  touch library/ok
fi
[ -f regions.bed ] || { python3 "$HKSB_REPO/scripts/make_partition.py" region query "$Q" regions.bed "$CEN" > regions.log || { cat regions.log; die "regions failed"; }; }
for k in 63 47; do
  n=kr$k; db=kdb_$k
  if [ ! -f "$db.ok" ]; then
    [ ! -e "$db" ] || die "$D/$db is left from an unfinished build; move it aside and resubmit"
    mkdir "$db"; cp -r taxonomy "$db/taxonomy"
    while read -r f; do kraken2-build --no-masking --add-to-library "$f" --db "$db"; done < files > "$db.log" 2>&1 || { tail -20 "$db.log"; die "adding to $db failed"; }
    tm "kraken_build_$k" kraken2-build --build --db "$db" --kmer-len "$k" --minimizer-len 31 --minimizer-spaces 0 --threads "$T" >> "$db.log" 2>&1 || { tail -20 "$db.log"; die "building $db failed"; }
    touch "$db.ok"
  fi
  if [ ! -f "bed/$n.bed" ]; then
    tm "kraken_query_$k" kraken2 --db "$db" --threads "$T" --minimum-hit-groups 0 --output "$n.out" "$Q" 2> "$n.log" || { tail -20 "$n.log"; die "kraken2 query failed"; }
    "$KTOOLS/kraken_bed" "$n.out" "$QN" taxids.tsv "$k" "bed/part.$n" | tee "res/$n.kmers" || die "conversion failed"
    grep -q KRAKEN_BED_DONE "res/$n.kmers" || die "conversion is incomplete"; mv "bed/part.$n" "bed/$n.bed"
  fi
  if [ ! -f "bed/$n.smooth.bed" ]; then
    tm "smooth_$n" "$HKS" smooth --feature-hierarchy "$H" -i "bed/$n.bed" -o "bed/part.$n.smooth" --no-header -t 8 2> "smooth_$n.log" || { tail -20 "smooth_$n.log"; die "smoothing failed"; }
    mv "bed/part.$n.smooth" "bed/$n.smooth.bed"
  fi
  for x in "" .smooth; do
    "$LADDER" "$H" "$QN" - "$n$x" "$k:bed/$n$x.bed" > "res/$n$x.part"; grep -q LADDER_DONE "res/$n$x.part" || die "scoring $n$x is incomplete"; mv "res/$n$x.part" "res/$n$x.tsv"
    "$KTOOLS/compare_tools" "$H" "$QN" regions.bed "$k" "$FB/bed/k$k$x.bed" "bed/$n$x.bed" "hks_vs_$n$x" > "res/compare$k$x.part"; grep -q COMPARE_DONE "res/compare$k$x.part" || die "comparison $k$x is incomplete"; mv "res/compare$k$x.part" "res/compare$k$x.tsv"
  done
done
ls -l kdb_*/hash.k2d | awk '{print "size_bytes", $5, $9}' | tee sizes.txt
cat res/*.tsv > summary.tsv; du -sh .; grep -hP '\ttotal\t' res/compare*.tsv
echo KRAKEN63_DONE
